import configparser
import datetime
import email
import json
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

import pandas as pd
import pytest

from dissectBCL.fakeNews import (
    MAIL_SILENT_ATTEMPTS,
    RESTART_NOTICE,
    buildContaminationDic,
    gatherFinalMetrics,
    getPhixBarcodes,
    isPhixBarcode,
    mailHome,
    parseAvitiLoadingFormat,
    parseAvitiPhixByLane,
    parseAvitiRunOutcome,
    pushParkour,
    shipFiles,
)


def _write_test_config(bioinfo_dir, seqfac_dir):
    config = configparser.ConfigParser()
    config["Internals"] = {
        "PIs": "goodpi,brokenpi",
        "seqDir": "sequencing_data",
        "fex": "False",
    }
    config["communication"] = {"fromAddress": "someone@example.com"}
    config["Dirs"] = {
        "bioinfoCoreDir": str(bioinfo_dir),
        "seqFacDir": str(seqfac_dir),
    }
    return config


def _make_project(outPath, project, pi_seqdata_base):
    """
    Create a Project_*/FASTQC_Project_* pair under outPath, mirroring what
    postmux() leaves behind for shipFiles() to pick up.
    """
    projectPath = outPath / project
    fqcPath = outPath / project.replace("Project_", "FASTQC_Project_")
    projectPath.mkdir()
    fqcPath.mkdir()
    (projectPath / "sample_R1.fastq.gz").write_bytes(b"fake-gzip-bytes")
    (fqcPath / "multiqc_report.html").write_text("<html></html>")
    pi_seqdata_base.mkdir(parents=True, exist_ok=True)
    return projectPath, fqcPath


def _fake_copytree(src, dst):
    """
    Stand-in for shutil.copytree that fails for the "broken" project's
    trees (simulating e.g. a disk error), and does a trivial real copy
    otherwise, without recursing back into the patched shutil.copytree.
    """
    src = Path(src)
    if "brokenpi" in src.name:
        raise OSError("disk full (simulated)")
    dst = Path(dst)
    dst.mkdir(parents=True)
    for f in src.iterdir():
        (dst / f.name).write_bytes(f.read_bytes())


class Test_shipFiles_per_project_isolation:
    @patch("dissectBCL.fakeNews.mailHome")
    @patch("dissectBCL.fakeNews.fetchLatestSeqDir")
    @patch("dissectBCL.fakeNews.shutil.copytree", side_effect=_fake_copytree)
    def test_one_project_failing_does_not_block_siblings(
        self, mock_copytree, mock_fetchLatestSeqDir, mock_mailHome, tmp_path
    ):
        outLane = "250101_M001_0001_AAAA_lanes_1"
        outPath = tmp_path / outLane
        outPath.mkdir()

        good_base = tmp_path / "data" / "goodpi" / "sequencing_data"
        broken_base = tmp_path / "data" / "brokenpi" / "sequencing_data"
        mock_fetchLatestSeqDir.side_effect = lambda config, PI: (
            good_base if PI == "goodpi" else broken_base
        )

        _make_project(outPath, "Project_1_jdoe_goodpi", good_base)
        _make_project(outPath, "Project_2_jdoe_brokenpi", broken_base)

        bioinfo_dir = tmp_path / "bioinfo"
        bioinfo_dir.mkdir()
        config = _write_test_config(bioinfo_dir, tmp_path / "seqfac")

        result = shipFiles(outPath, config)

        # The broken project is reported as failed, and doesn't take the
        # whole run down with it.
        assert result["failedProjects"] == ["Project_2_jdoe_brokenpi"]
        failedEntry = result["shipDic"]["Project_2_jdoe_brokenpi"]
        assert failedEntry["status"] == "FAILED"
        assert "disk full" in failedEntry["error"]

        # The sibling project still shipped successfully.
        goodEntry = result["shipDic"]["Project_1_jdoe_goodpi"]
        assert goodEntry[0] == "Copied"
        assert (good_base / outLane / "Project_1_jdoe_goodpi").exists()
        assert (good_base / outLane / "FASTQC_Project_1_jdoe_goodpi").exists()

        # The broken project never got anything copied into place.
        assert not (broken_base / outLane / "Project_2_jdoe_brokenpi").exists()
        assert not (broken_base / outLane / "FASTQC_Project_2_jdoe_brokenpi").exists()

        # Failure is loud: a dedicated email was sent for the failed project.
        mock_mailHome.assert_called_once()
        subject = mock_mailHome.call_args.args[0]
        assert "SHIPPING FAILED" in subject
        assert "Project_2_jdoe_brokenpi" in subject


class Test_shipFiles_deliverTo_membership:
    @patch("dissectBCL.fakeNews.fetchLatestSeqDir")
    def test_deliver_to_key_ships_internally_even_when_absent_from_pi_list(
        self, mock_fetchLatestSeqDir, tmp_path
    ):
        # Project string still carries the PI's previous Parkour name
        # ("cabezas-wallscheid"); only a deliverTo override maps it to the
        # current internal PI dir - the raw token is not in [Internals] PIs.
        outLane = "260818_A00931_0932_BHNHMNDRX7_lanes_2"
        outPath = tmp_path / outLane
        outPath.mkdir()

        seq_base = tmp_path / "data" / "cabezas" / "sequencing_data"
        mock_fetchLatestSeqDir.return_value = seq_base

        _make_project(outPath, "Project_4035_Demollin_Cabezas-Wallscheid", seq_base)

        bioinfo_dir = tmp_path / "bioinfo"
        bioinfo_dir.mkdir()
        config = configparser.ConfigParser()
        config["Internals"] = {
            "PIs": "cabezas,akhtar",
            "seqDir": "sequencing_data",
            "fex": "False",
            "deliverTo": '{"cabezas-wallscheid": "cabezas"}',
        }
        config["communication"] = {"fromAddress": "someone@example.com"}
        config["Dirs"] = {
            "bioinfoCoreDir": str(bioinfo_dir),
            "seqFacDir": str(tmp_path / "seqfac"),
        }

        result = shipFiles(outPath, config)

        assert result["failedProjects"] == []
        entry = result["shipDic"]["Project_4035_Demollin_Cabezas-Wallscheid"]
        assert entry[0] == "Copied"
        assert (
            seq_base / outLane / "Project_4035_Demollin_Cabezas-Wallscheid"
        ).exists()


@patch("dissectBCL.fakeNews.sendMqcReports")
@patch("dissectBCL.fakeNews.fetchLatestSeqDir")
def test_shipFiles_uses_each_pi_volume(mock_fetch_latest, mock_send_mqc, tmp_path):
    outLane = "250101_M001_0001_AAAA_lanes_1"
    outPath = tmp_path / outLane
    outPath.mkdir()
    good_base = tmp_path / "data" / "goodpi" / "sequencing_data"
    other_base = tmp_path / "data" / "otherpi" / "sequencing_data"
    mock_fetch_latest.side_effect = lambda config, PI: (
        good_base if PI == "goodpi" else other_base
    )
    _make_project(outPath, "Project_1_jdoe_goodpi", good_base)
    _make_project(outPath, "Project_2_jdoe_otherpi", other_base)
    config = _write_test_config(tmp_path / "bioinfo", tmp_path / "seqfac")
    config["Internals"]["PIs"] = "goodpi,otherpi"

    result = shipFiles(outPath, config)

    assert set(result["shipDic"]) == {
        "Project_1_jdoe_goodpi",
        "Project_2_jdoe_otherpi",
    }
    assert (good_base / outLane / "Project_1_jdoe_goodpi").exists()
    assert (other_base / outLane / "Project_2_jdoe_otherpi").exists()
    mock_send_mqc.assert_called_once_with(outPath, config["Dirs"])


def _mail_config():
    config = configparser.ConfigParser()
    config["communication"] = {
        "subject": "dissectBCL",
        "fromAddress": "sender@example.com",
        "finishedTo": "someone@example.com",
        "bioinfoCore": "core@example.com",
        "host": "localhost",
    }
    return config


class Test_mailHome_throttling:
    @patch("dissectBCL.fakeNews.getVersion", return_value="0.0.0")
    @patch("dissectBCL.fakeNews.smtplib.SMTP")
    def test_repeats_silent_then_throttled_after_five(
        self, mock_smtp, mock_getversion, tmp_path, monkeypatch
    ):
        # _MAIL_LOCK_DIR is a module-level Path; point it at a scratch dir
        # for this test instead of the real system tempdir.
        monkeypatch.setattr("dissectBCL.fakeNews._MAIL_LOCK_DIR", tmp_path / "locks")

        config = _mail_config()
        sent = mock_smtp.return_value.sendmail

        for _ in range(MAIL_SILENT_ATTEMPTS):
            mailHome("same subject", "<p>boom</p>", config)
        assert sent.call_count == MAIL_SILENT_ATTEMPTS

        # 6th occurrence: throttled, no new send.
        mailHome("same subject", "<p>boom</p>", config)
        assert sent.call_count == MAIL_SILENT_ATTEMPTS

        # A different subject is tracked independently and still sends.
        mailHome("different subject", "<p>boom</p>", config)
        assert sent.call_count == MAIL_SILENT_ATTEMPTS + 1


class Test_mailHome_fatal:
    @patch("dissectBCL.fakeNews.getVersion", return_value="0.0.0")
    @patch("dissectBCL.fakeNews.smtplib.SMTP")
    def test_restart_notice_only_when_fatal(
        self, mock_smtp, mock_getversion, tmp_path, monkeypatch
    ):
        monkeypatch.setattr("dissectBCL.fakeNews._MAIL_LOCK_DIR", tmp_path / "locks")
        config = _mail_config()
        sent = mock_smtp.return_value.sendmail

        mailHome("plain subject", "<p>boom</p>", config)
        mailHome("fatal subject", "<p>boom</p>", config, fatal=True)

        bodies = [
            "".join(
                part.get_payload(decode=True).decode()
                for part in email.message_from_string(c.args[2]).walk()
                if part.get_content_type() == "text/html"
            )
            for c in sent.call_args_list
        ]
        assert "NOT restart" not in bodies[0]
        assert RESTART_NOTICE in bodies[1]

    @patch("dissectBCL.fakeNews.getVersion", return_value="0.0.0")
    @patch("dissectBCL.fakeNews.smtplib.SMTP")
    def test_fatal_mail_is_never_throttled(
        self, mock_smtp, mock_getversion, tmp_path, monkeypatch
    ):
        monkeypatch.setattr("dissectBCL.fakeNews._MAIL_LOCK_DIR", tmp_path / "locks")
        config = _mail_config()
        n = MAIL_SILENT_ATTEMPTS + 3

        for _ in range(n):
            mailHome("same subject", "<p>boom</p>", config, fatal=True)

        assert mock_smtp.return_value.sendmail.call_count == n

    # Stage failures in postmux use a lane folder (a Path) as the subject.
    @patch("dissectBCL.fakeNews.getVersion", return_value="0.0.0")
    @patch("dissectBCL.fakeNews.smtplib.SMTP")
    def test_path_subject_is_mailed(
        self, mock_smtp, mock_getversion, tmp_path, monkeypatch
    ):
        monkeypatch.setattr("dissectBCL.fakeNews._MAIL_LOCK_DIR", tmp_path / "locks")

        mailHome(tmp_path / "lane1", "<p>boom</p>", _mail_config(), fatal=True)

        mock_smtp.return_value.sendmail.assert_called_once()


class _FakeSampleSheet:
    def __init__(self, ssDic):
        self.ssDic = ssDic


def _parkour_config(url="https://parkour.example.com"):
    config = configparser.ConfigParser()
    config["parkour"] = {
        "URL": url,
        "user": "u",
        "password": "p",
        "cert": "",
    }
    return config


class Test_pushParkour_aviti_outBaseDir:
    @patch("dissectBCL.fakeNews.requests.post")
    def test_reads_RunStats_from_outBaseDir_not_config_outputDir(
        self, mock_post, tmp_path
    ):
        """
        Aviti output nests under a serial-ID subdir (e.g. AV251009), which
        outputDir_aviti alone does not include. pushParkour must read
        RunStats.json from the caller-supplied outBaseDir (the actual,
        nested location), not reconstruct a flat path from config.
        """
        mock_post.return_value.status_code = 200
        outLane = "20260804_AV251009_run1_lanes_1"
        flatOutputDir = tmp_path / "flat_outputDir_aviti"
        flatOutputDir.mkdir()
        nestedOutBaseDir = tmp_path / "nested" / "AV251009"
        nestedOutBaseDir.mkdir(parents=True)
        (nestedOutBaseDir / outLane).mkdir()
        (nestedOutBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 1000,
                            "Reads": [{"PercentQ30": 90.0}],
                            "PercentQ30": 95.0,
                            "PercentAssignedReads": 80.0,
                        }
                    ]
                }
            )
        )

        # Create RunParameters.json with AVITI metadata
        run_params_json = {
            "AdvancedSettings": {
                "PolonyDensity": "HighDensity",
                "CustomRecipeName": "v3.3-EnhancedShortInsert-StdAmp.rec",
                "ShiftPmgBy": 12,
            },
        }
        (tmp_path / "flowcellBase").mkdir(parents=True, exist_ok=True)
        (tmp_path / "flowcellBase" / "RunParameters.json").write_text(
            json.dumps(run_params_json)
        )

        config = configparser.ConfigParser()
        config["Dirs"] = {"outputDir_aviti": str(flatOutputDir)}
        config["parkour"] = {
            "URL": "https://parkour.example.com",
            "user": "u",
            "password": "p",
            "cert": "",
        }
        sampleSheet = _FakeSampleSheet({outLane: {}})

        pushParkour(
            "20260804_AV251009_run1",
            sampleSheet,
            config,
            None,
            "aviti",
            outBaseDir=nestedOutBaseDir,
        )

        mock_post.assert_called_once()

    @patch("dissectBCL.fakeNews.requests.post")
    def test_corrupt_run_parameters_keeps_the_run_stats_values(
        self, mock_post, tmp_path
    ):
        mock_post.return_value.status_code = 200
        outLane = "20260804_AV251009_run1_lanes_1"
        outBaseDir = tmp_path / "AV251009"
        (outBaseDir / outLane).mkdir(parents=True)
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 1000,
                            "Reads": [{"PercentQ30": 90.0}],
                            "PercentQ30": 95.0,
                            "PercentAssignedReads": 80.0,
                        }
                    ]
                }
            )
        )
        (tmp_path / "flowcellBase").mkdir()
        (tmp_path / "flowcellBase" / "RunParameters.json").write_text("{not json")
        config = configparser.ConfigParser()
        config["Dirs"] = {"outputDir_aviti": str(tmp_path)}
        config["parkour"] = {
            "URL": "https://parkour.example.com",
            "user": "u",
            "password": "p",
            "cert": "",
        }

        pushParkour(
            "20260804_AV251009_run1",
            _FakeSampleSheet({outLane: {}}),
            config,
            tmp_path / "flowcellBase",
            "aviti",
            outBaseDir=outBaseDir,
        )

        _, kwargs = mock_post.call_args
        assert json.loads(kwargs["data"]["matrix"]) == [
            {
                "name": "Lane 1",
                "reads_pf": 1000.0,
                "read_1": 90.0,
                "cluster_pf": 95.0,
                "undetermined_indices": 20.0,
            }
        ]

    @patch("dissectBCL.fakeNews.requests.post")
    def test_payload_flowcell_id_and_matrix_content(self, mock_post, tmp_path):
        """
        The POST body must carry the *last* underscore-delimited token of
        the flowcell folder name as flowcell_id (Aviti has no leading-letter
        or hyphen stripping, unlike Illumina), and a matrix whose fields are
        derived correctly from RunStats.json: reads_pf from NumPolonies,
        read_1/read_2 from the two Reads entries, undetermined_indices as
        the complement of PercentAssignedReads.
        """
        mock_post.return_value.status_code = 200
        outLane = "run1_lanes_1"
        outBaseDir = tmp_path / "aviti_out"
        outBaseDir.mkdir()
        (outBaseDir / outLane).mkdir()
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 1234,
                            "Reads": [
                                {"PercentQ30": 91.5},
                                {"PercentQ30": 88.25},
                            ],
                            "PercentQ30": 90.0,
                            "PercentAssignedReads": 97.3,
                        }
                    ]
                }
            )
        )

        # Create RunParameters.json with AVITI metadata
        run_params_json = {
            "AdvancedSettings": {
                "PolonyDensity": "StandardDensity",
                "CustomRecipeName": "Standard.rec",
                "ShiftPmgBy": 0,
            },
        }
        (tmp_path / "flowcellBase").mkdir(parents=True, exist_ok=True)
        (tmp_path / "flowcellBase" / "RunParameters.json").write_text(
            json.dumps(run_params_json)
        )
        (tmp_path / "flowcellBase" / "RunManifest.csv").write_text(
            "[SAMPLES]\nSampleName,Index1,Index2,Lane\ns1,ACGT,TTGA,1\ns2,CCGT,AAGA,2\n"
        )

        config = _parkour_config()
        sampleSheet = _FakeSampleSheet({outLane: {}})

        pushParkour(
            "20260804_AV251009_myrun",
            sampleSheet,
            config,
            tmp_path / "flowcellBase",
            "aviti",
            outBaseDir=outBaseDir,
        )

        _, kwargs = mock_post.call_args
        assert kwargs["data"]["flowcell_id"] == "myrun"
        matrix = json.loads(kwargs["data"]["matrix"])
        assert matrix == [
            {
                "reads_pf": 1234,
                "read_1": 91.5,
                "read_2": 88.25,
                "cluster_pf": 90.0,
                "undetermined_indices": 2.7,
                "name": "Lane 1",
                "polony_density": "StandardDensity",
                "custom_recipe": "Standard",
                "pmg_shift": 0,
                "lane_loading_format": "2 pools",
            }
        ]

    @patch("dissectBCL.fakeNews.requests.post")
    def test_single_read_omits_read_2(self, mock_post, tmp_path):
        """Single-end Aviti runs only report one Reads entry; read_2 is omitted, not null."""
        mock_post.return_value.status_code = 200
        outLane = "run1_lanes_1"
        outBaseDir = tmp_path / "aviti_out"
        outBaseDir.mkdir()
        (outBaseDir / outLane).mkdir()
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 500,
                            "Reads": [{"PercentQ30": 80.0}],
                            "PercentQ30": 80.0,
                            "PercentAssignedReads": 90.0,
                        }
                    ]
                }
            )
        )

        # Create RunParameters.json with AVITI metadata
        run_params_json = {
            "AdvancedSettings": {
                "PolonyDensity": "HighDensity",
                "CustomRecipeName": "v3.3x-EnhancedShortInsert.rec",
                "ShiftPmgBy": 5,
            },
        }
        (tmp_path / "flowcellBase").mkdir(parents=True, exist_ok=True)
        (tmp_path / "flowcellBase" / "RunParameters.json").write_text(
            json.dumps(run_params_json)
        )

        config = _parkour_config()
        sampleSheet = _FakeSampleSheet({outLane: {}})

        pushParkour(
            "20260804_AV251009_myrun",
            sampleSheet,
            config,
            tmp_path / "flowcellBase",
            "aviti",
            outBaseDir=outBaseDir,
        )

        matrix = json.loads(mock_post.call_args.kwargs["data"]["matrix"])
        assert "read_2" not in matrix[0]

    @patch("dissectBCL.fakeNews.requests.post")
    def test_return_value_is_passed_through(self, mock_post, tmp_path):
        """Callers (flowCellClass.fakenews) rely on the response being returned."""
        outLane = "run1_lanes_1"
        outBaseDir = tmp_path / "aviti_out"
        outBaseDir.mkdir()
        (outBaseDir / outLane).mkdir()
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 500,
                            "Reads": [{"PercentQ30": 80.0}],
                            "PercentQ30": 80.0,
                            "PercentAssignedReads": 90.0,
                        }
                    ]
                }
            )
        )
        sentinel = Mock(status_code=200)
        mock_post.return_value = sentinel
        config = _parkour_config()
        sampleSheet = _FakeSampleSheet({outLane: {}})

        result = pushParkour(
            "20260804_AV251009_myrun",
            sampleSheet,
            config,
            None,
            "aviti",
            outBaseDir=outBaseDir,
        )

        assert result is sentinel

    @patch("dissectBCL.fakeNews.mailHome")
    @patch("dissectBCL.fakeNews.requests.post")
    def test_non_200_response_mails_but_does_not_abort(
        self, mock_post, mock_mailHome, tmp_path
    ):
        """A non-200 Parkour response must not be swallowed silently, but
        pushing stats is best-effort: unlike pullParkour it must not raise
        or otherwise take the pipeline down."""
        mock_post.return_value.status_code = 500
        outLane = "run1_lanes_1"
        outBaseDir = tmp_path / "aviti_out"
        outBaseDir.mkdir()
        (outBaseDir / outLane).mkdir()
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps(
                {
                    "Lanes": [
                        {
                            "Lane": 1,
                            "NumPolonies": 500,
                            "Reads": [{"PercentQ30": 80.0}],
                            "PercentQ30": 80.0,
                            "PercentAssignedReads": 90.0,
                        }
                    ]
                }
            )
        )
        config = _parkour_config()
        sampleSheet = _FakeSampleSheet({outLane: {}})

        result = pushParkour(
            "20260804_AV251009_myrun",
            sampleSheet,
            config,
            None,
            "aviti",
            outBaseDir=outBaseDir,
        )

        assert result.status_code == 500
        mock_mailHome.assert_called_once()
        assert "500" in mock_mailHome.call_args.args[1]


class Test_pushParkour_illumina:
    def _write_quality_metrics(self, path):
        pd.DataFrame(
            {
                "Lane": [1, 1, 1, 1],
                "SampleID": ["Undetermined", "Undetermined", "Sample1", "Sample1"],
                "YieldQ30": [100, 100, 900, 900],
                "ReadNumber": [1, 2, 1, 2],
                "% Q30": [0.5, 0.5, 0.9, 0.85],
                "Yield": [200, 200, 1000, 1000],
            }
        ).to_csv(path, index=False)

    @patch("dissectBCL.fakeNews.requests.post")
    @patch("dissectBCL.fakeNews.interop.summary")
    @patch("dissectBCL.fakeNews.interop.read")
    def test_computed_lane_metrics_and_flowcell_id_hyphen_stripping(
        self, mock_iop_read, mock_iop_summary, mock_post, tmp_path
    ):
        mock_post.return_value.status_code = 200
        outLane = "run1_lanes_1"
        outputDir = tmp_path / "illumina_out"
        reportsDir = outputDir / outLane / "Reports"
        reportsDir.mkdir(parents=True)
        # Create RunParameters.xml with WorkflowType
        run_params_xml = """<?xml version="1.0"?>
<RunParameters>
  <WorkflowType>NovaSeqXp</WorkflowType>
</RunParameters>"""
        (tmp_path / "flowcellBase").mkdir(parents=True, exist_ok=True)
        (tmp_path / "flowcellBase" / "RunParameters.xml").write_text(run_params_xml)
        # Create Quality_Metrics.csv
        self._write_quality_metrics(reportsDir / "Quality_Metrics.csv")

        mock_iop_summary.return_value = [
            {
                "ReadNumber": 1,
                "Lane": 1,
                "Reads Pf": 5000000.0,
                "% Occupied": 93.44,
                "Projected Yield G": 50.0,
                "% Aligned": 0.85,
                "% Pf": 90.0,
            },
        ]
        config = _parkour_config()
        config["Dirs"] = {"outputDir_illumina": str(outputDir)}
        sampleSheet = _FakeSampleSheet({outLane: {}})
        pushParkour(
            "some-HCCMWDRXY",
            sampleSheet,
            config,
            tmp_path / "flowcellBase",
            "illumina",
        )
        _, kwargs = mock_post.call_args
        assert kwargs["data"]["flowcell_id"] == "HCCMWDRXY"
        matrix = json.loads(kwargs["data"]["matrix"])
        assert matrix == [
            {
                "reads_pf": 5000000.0,
                "undetermined_indices": 10.0,
                "read_1": 90.0,
                "read_2": 85.0,
                "cluster_pf": 90.0,
                "name": "Lane 1",
                "lane_loading_format": "XP",
                "percent_occupied": 93.44,
                "gb_yield": 50.0,
                "phix_alignment_rate": 85.0,
                "percent_pf": 90.0,
            }
        ]

    @patch("dissectBCL.fakeNews.requests.post")
    @patch("dissectBCL.fakeNews.interop.read")
    def test_unreadable_interop_keeps_the_quality_metrics_values(
        self, mock_iop_read, mock_post, tmp_path
    ):
        mock_post.return_value.status_code = 200
        mock_iop_read.side_effect = RuntimeError("no InterOp folder")
        outLane = "run1_lanes_1"
        outputDir = tmp_path / "illumina_out"
        reportsDir = outputDir / outLane / "Reports"
        reportsDir.mkdir(parents=True)
        (tmp_path / "flowcellBase").mkdir()
        self._write_quality_metrics(reportsDir / "Quality_Metrics.csv")
        config = _parkour_config()
        config["Dirs"] = {"outputDir_illumina": str(outputDir)}

        pushParkour(
            "some-HCCMWDRXY",
            _FakeSampleSheet({outLane: {}}),
            config,
            tmp_path / "flowcellBase",
            "illumina",
        )

        _, kwargs = mock_post.call_args
        assert json.loads(kwargs["data"]["matrix"]) == [
            {
                "undetermined_indices": 10.0,
                "read_1": 90.0,
                "read_2": 85.0,
                "cluster_pf": 90.0,
                "name": "Lane 1",
            }
        ]

    @patch("dissectBCL.fakeNews.requests.post")
    @patch("dissectBCL.fakeNews.interop.summary")
    @patch("dissectBCL.fakeNews.interop.read")
    def test_lane_dir_without_quality_metrics_does_not_cost_the_other_lanes(
        self, mock_iop_read, mock_iop_summary, mock_post, tmp_path
    ):
        mock_post.return_value.status_code = 200
        mock_iop_summary.return_value = [
            {"ReadNumber": 1, "Lane": 1, "Reads Pf": 5000000.0},
        ]
        outputDir = tmp_path / "illumina_out"
        goodReports = outputDir / "run1_lanes_1" / "Reports"
        goodReports.mkdir(parents=True)
        (outputDir / "run1_lanes_2" / "Reports").mkdir(parents=True)
        (tmp_path / "flowcellBase").mkdir()
        self._write_quality_metrics(goodReports / "Quality_Metrics.csv")
        config = _parkour_config()
        config["Dirs"] = {"outputDir_illumina": str(outputDir)}

        pushParkour(
            "some-HCCMWDRXY",
            _FakeSampleSheet({"run1_lanes_2": {}, "run1_lanes_1": {}}),
            config,
            tmp_path / "flowcellBase",
            "illumina",
        )

        _, kwargs = mock_post.call_args
        matrix = json.loads(kwargs["data"]["matrix"])
        assert [lane["name"] for lane in matrix] == ["Lane 1"]
        assert matrix[0]["reads_pf"] == 5000000.0
        assert matrix[0]["read_1"] == 90.0


class Test_buildContaminationDic:
    def _ssdf(self, sampleID, organism="mouse (GRCm39)"):
        return pd.DataFrame({"Sample_ID": [sampleID], "Organism": [[organism]]})

    def test_reads_primary_report_only_when_no_escalation(self, tmp_path):
        outPath = tmp_path / "lane"
        sampleDir = outPath / "FASTQC_Project_1_proj" / "Sample_S1"
        sampleDir.mkdir(parents=True)
        (sampleDir / "S1.rep").write_text(
            "5.0\t50\t50\tU\t0\tunclassified\n95.0\t950\t950\tS\t10090\tmouse\n"
        )

        result = buildContaminationDic(outPath, self._ssdf("S1"))

        assert result["S1"][0] == 0.95  # fraction: top hit (950) / total (1000)
        assert result["S1"][1] == "mouse"
        assert result["S1"][2] == "mouse (GRCm39)"
        assert result["S1"][3] == ""  # no extended screening happened

    def test_includes_extended_top_hit_when_escalated(self, tmp_path):
        outPath = tmp_path / "lane"
        sampleDir = outPath / "FASTQC_Project_1_proj" / "Sample_S1"
        sampleDir.mkdir(parents=True)
        (sampleDir / "S1.rep").write_text(
            "94.0\t940\t940\tU\t0\tunclassified\n6.0\t60\t60\tS\t10090\tmouse\n"
        )
        (sampleDir / "S1.extended.krakenreport").write_text(
            "5.0\t50\t50\tU\t0\tunclassified\n95.0\t950\t950\tS\t3702\tarabidopsis\n"
        )

        result = buildContaminationDic(outPath, self._ssdf("S1"))

        assert result["S1"][3] == "arabidopsis"

    def test_empty_primary_report_yields_NA_row(self, tmp_path):
        outPath = tmp_path / "lane"
        sampleDir = outPath / "FASTQC_Project_1_proj" / "Sample_S1"
        sampleDir.mkdir(parents=True)
        (sampleDir / "S1.rep").write_text("")

        result = buildContaminationDic(outPath, self._ssdf("S1"))

        assert result["S1"] == ["NA", "None", "mouse (GRCm39)", ""]


def _phix_config():
    config = configparser.ConfigParser()
    config["phix"] = {
        "aviti": "ATGTCGCTAG+CTAGCTCGTA, CACAGATCGT+ACGAGAGTCT,"
        "GCACATAGTC+GACTACTAGC, TGTGTCGACA+TGTCTGACAG",
        "illumina": "GGGGGGGGGG+AGATCTCGGT, GGGGGGGGGG",
    }
    return config


class Test_getPhixBarcodes:
    def test_parses_pairs_and_single_index(self):
        assert getPhixBarcodes(_phix_config(), "novaseq") == [
            ("GGGGGGGGGG", "AGATCTCGGT"),
            ("GGGGGGGGGG",),
        ]

    def test_missing_section_means_no_phix(self):
        assert getPhixBarcodes(configparser.ConfigParser(), "aviti") == []

    def test_swapped_or_extra_indices_do_not_match(self):
        known = [("ATGTCGCTAG", "CTAGCTCGTA")]
        assert isPhixBarcode(["ATGTCGCT", "CTAGCTCG"], known)
        assert not isPhixBarcode(["CTAGCTCGTA", "ATGTCGCTAG"], known)
        assert not isPhixBarcode(["ATGTCGCTAG"], known)


class Test_gatherFinalMetrics_aviti:
    def test_computes_run_and_sample_metrics(self, tmp_path):
        outLane = "run1_lanes_1"
        outBaseDir = tmp_path / "out"
        outPath = outBaseDir / outLane
        outPath.mkdir(parents=True)
        (outPath / "RunStats.json").write_text(
            json.dumps({"NumPolonies": 1000, "PercentAssignedReads": 80.0})
        )
        pd.DataFrame(
            {
                "I1": ["GCACATAGTC", "AAAA", "ATGTCGCT", "GGGG"],
                "I2": ["GACTACTAGC", "CCCC", "CTAGCTCG", "TTTT"],
                "Count": [700, 50, 100, 30],
            }
        ).to_csv(outPath / "UnassignedSequences.csv", index=False)

        ssdf = pd.DataFrame(
            {
                "Sample_ID": ["S1"],
                "Sample_Name": ["SampleOne"],
                "Sample_Project": ["P1"],
                "reqDepth": [1000000],
                "gotDepth": [800000],
            }
        )
        ssDic = {
            "sampleSheet": ssdf,
            "mask": "Y100;I8;I8;Y100",
            "mismatch": {"BarcodeMismatchesIndex1": 1},
            "P5RC": False,
        }
        flowcell = SimpleNamespace(
            outBaseDir=outBaseDir,
            sampleSheet=SimpleNamespace(ssDic={outLane: ssDic}),
            sequencer="aviti",
            startTime=datetime.datetime.now(),
            bclPath=tmp_path,
            flowcellID="FCID123",
            transferTime=datetime.timedelta(minutes=1),
            exitStats={},
            config=_phix_config(),
        )

        result = gatherFinalMetrics(outLane, flowcell)

        assert result["undetermined"] == 200
        assert result["totalReads"] == 1000
        # PhiX control pairs (10 nt and truncated 8 nt) are kept out of the top list
        assert result["topBarcodes"] == {
            "AAAA+CCCC": [0.0, 0.06],
            "GGGG+TTTT": [0.0, 0.03],
        }
        assert result["phixBarcodes"] == {
            "GCACATAGTC+GACTACTAGC": [0.0, 0.8],
            "ATGTCGCT+CTAGCTCG": [0.0, 0.11],
        }
        assert result["optDup"] == [["P1", "S1", "SampleOne", "NA", 0.8, 800000]]
        assert result["contamination"] == {}
        assert result["flowcellID"] == "FCID123"
        assert result["outLane"] == outLane
        assert result["barcodeMask"] == "Y100;I8;I8;Y100"
        assert result["P5RC"] is False
        assert result["sequencer"] == "aviti"


class Test_gatherFinalMetrics_illumina_barcodes:
    @staticmethod
    def _run(tmp_path, topCsv, undPerLane):
        outLane = "run1_lanes_1_2"
        outBaseDir = tmp_path / "out"
        reports = outBaseDir / outLane / "Reports"
        reports.mkdir(parents=True)
        pd.DataFrame(
            {
                "Lane": [1, 2] + sorted(undPerLane),
                "SampleID": ["S1", "S1"] + ["Undetermined"] * len(undPerLane),
                "# Reads": [500, 500] + [undPerLane[k] for k in sorted(undPerLane)],
            }
        ).to_csv(reports / "Demultiplex_Stats.csv", index=False)
        (reports / "Top_Unknown_Barcodes.csv").write_text(topCsv)
        ssdf = pd.DataFrame(
            {
                "Sample_ID": ["S1"],
                "Sample_Name": ["SampleOne"],
                "Sample_Project": ["P1"],
                "reqDepth": [1000000],
                "gotDepth": [800000],
            }
        )
        ssDic = {
            "sampleSheet": ssdf,
            "mask": "Y100;I8;I8;Y100",
            "mismatch": {"BarcodeMismatchesIndex1": 1},
            "P5RC": False,
        }
        flowcell = SimpleNamespace(
            outBaseDir=outBaseDir,
            sampleSheet=SimpleNamespace(ssDic={outLane: ssDic}),
            sequencer="novaseq",
            startTime=datetime.datetime.now(),
            bclPath=tmp_path,
            flowcellID="FCID123",
            transferTime=datetime.timedelta(minutes=1),
            exitStats={},
            config=_phix_config(),
        )
        return gatherFinalMetrics(outLane, flowcell)

    def test_phix_apart_and_lanes_summed(self, tmp_path):
        top = (
            "Lane,index,index2,# Reads,% of Unknown Barcodes,% of All Reads\n"
            "1,GGGGGGGG,AGATCTCG,6000000,0.6,0.1\n"
            "1,AAAAAAAA,CCCCCCCC,1000000,0.1,0.1\n"
            "1,GGGGGGGG,TGCTCATG,500000,0.05,0.1\n"
            "2,GGGGGGGGGG,AGATCTCGGT,3000000,0.6,0.1\n"
            "2,AAAAAAAA,CCCCCCCC,1000000,0.2,0.1\n"
            "2,TTTTTTTT,CCCCCCCC,500000,0.1,0.1\n"
        )
        result = self._run(tmp_path, top, {1: 10000000, 2: 5000000})

        # lane-2 barcode appears too, and counts are summed over lanes
        top5 = result["topBarcodes"]
        assert list(top5) == [
            "AAAAAAAA+CCCCCCCC",
            "GGGGGGGG+TGCTCATG",
            "TTTTTTTT+CCCCCCCC",
        ]
        assert [v[0] for v in top5.values()] == [2.0, 0.5, 0.5]
        assert top5["AAAAAAAA+CCCCCCCC"][1] == pytest.approx(2000000 / 15000000)
        # PhiX recognised at 8 nt and at 10 nt
        assert list(result["phixBarcodes"]) == [
            "GGGGGGGG+AGATCTCG",
            "GGGGGGGGGG+AGATCTCGGT",
        ]

    def test_single_index_has_no_nan_and_is_phix(self, tmp_path):
        top = (
            "Lane,index,index2,# Reads,% of Unknown Barcodes,% of All Reads\n"
            "1,GGGGGGGG,,8000000,0.8,0.1\n"
            "1,AAAACAAA,,500000,0.05,0.1\n"
        )
        result = self._run(tmp_path, top, {1: 10000000})

        assert list(result["phixBarcodes"]) == ["GGGGGGGG"]
        assert list(result["topBarcodes"]) == ["AAAACAAA"]


class Test_parseAvitiLoadingFormat:
    @staticmethod
    def _manifest(tmp_path, lanes):
        rows = "".join(f"s{i},ACGT,TTGA,{lane}\n" for i, lane in enumerate(lanes))
        path = tmp_path / "RunManifest.csv"
        path.write_text(
            "[RUNVALUES]\nKeyName,Value\nlanenum,2\n\n"
            f"[SAMPLES]\nSampleName,Index1,Index2,Lane\n{rows}"
        )
        return path

    def test_same_pool_across_both_lanes(self, tmp_path):
        assert parseAvitiLoadingFormat(self._manifest(tmp_path, ["1+2"])) == "1 pool"

    def test_one_pool_per_lane(self, tmp_path):
        manifest = self._manifest(tmp_path, ["1", "1", "2"])
        assert parseAvitiLoadingFormat(manifest) == "2 pools"

    def test_single_lane_run(self, tmp_path):
        assert parseAvitiLoadingFormat(self._manifest(tmp_path, ["2"])) == "1 pool"

    def test_manifest_without_samples(self, tmp_path):
        path = tmp_path / "RunManifest.csv"
        path.write_text("[RUNVALUES]\nKeyName,Value\n")
        assert parseAvitiLoadingFormat(path) is None


class Test_parseAvitiPhixByLane:
    @staticmethod
    def _stats(tmp_path, lanes):
        path = tmp_path / "AvitiRunStats.json"
        path.write_text(
            json.dumps(
                {
                    "LaneStats": [
                        {"Lane": n, "Reads": [{"Read": "R1", "PhiXAlignmentRate": r}]}
                        for n, r in lanes
                    ]
                }
            )
        )
        return path

    def test_lane_zero_entries_map_by_list_order(self, tmp_path):
        path = self._stats(tmp_path, [(0, 4.84), (0, 4.97)])
        assert parseAvitiPhixByLane(path) == {1: 4.84, 2: 4.97}

    def test_filled_in_lane_numbers_are_used(self, tmp_path):
        path = self._stats(tmp_path, [(2, 1.5), (1, 2.5)])
        assert parseAvitiPhixByLane(path) == {2: 1.5, 1: 2.5}

    def test_null_rate_is_left_out(self, tmp_path):
        path = self._stats(tmp_path, [(0, None), (0, 3.0)])
        assert parseAvitiPhixByLane(path) == {2: 3.0}

    def test_unreadable_rate_keeps_the_other_lane(self, tmp_path):
        path = self._stats(tmp_path, [(0, "x"), (0, 3.0)])
        assert parseAvitiPhixByLane(path) == {2: 3.0}


class Test_parseAvitiRunOutcome:
    def test_outcome_is_returned(self, tmp_path):
        path = tmp_path / "RunUploaded.json"
        path.write_text('{"outcome": "OutcomeFailed"}')
        assert parseAvitiRunOutcome(path) == "OutcomeFailed"

    def test_missing_outcome_is_none(self, tmp_path):
        path = tmp_path / "RunUploaded.json"
        path.write_text("{}")
        assert parseAvitiRunOutcome(path) is None


class Test_pushParkour_aviti_phix_outcome:
    @staticmethod
    def _push(tmp_path, aviti_stats):
        outLane = "20260804_AV251009_run1_lanes_1_2"
        outBaseDir = tmp_path / "AV251009"
        (outBaseDir / outLane).mkdir(parents=True)
        lanes = [
            {
                "Lane": n,
                "NumPolonies": 1000,
                "Reads": [{"PercentQ30": 90.0}],
                "PercentQ30": 95.0,
                "PercentAssignedReads": 80.0,
            }
            for n in (1, 2)
        ]
        (outBaseDir / outLane / "RunStats.json").write_text(
            json.dumps({"Lanes": lanes})
        )
        runDir = tmp_path / "flowcellBase"
        runDir.mkdir()
        (runDir / "RunUploaded.json").write_text('{"outcome": "OutcomeStopped"}')
        if aviti_stats is not None:
            (runDir / "AvitiRunStats.json").write_text(aviti_stats)
        config = configparser.ConfigParser()
        config["Dirs"] = {"outputDir_aviti": str(tmp_path)}
        config["parkour"] = {
            "URL": "https://parkour.example.com",
            "user": "u",
            "password": "p",
            "cert": "",
        }
        with patch("dissectBCL.fakeNews.requests.post") as mock_post:
            mock_post.return_value.status_code = 200
            pushParkour(
                "20260804_AV251009_run1",
                _FakeSampleSheet({outLane: {}}),
                config,
                runDir,
                "aviti",
                outBaseDir=outBaseDir,
            )
        _, kwargs = mock_post.call_args
        return json.loads(kwargs["data"]["matrix"])

    def test_phix_per_lane_and_outcome_are_sent(self, tmp_path):
        stats = json.dumps(
            {
                "LaneStats": [
                    {"Lane": 0, "Reads": [{"PhiXAlignmentRate": 4.84}]},
                    {"Lane": 0, "Reads": [{"PhiXAlignmentRate": 4.97}]},
                ]
            }
        )
        matrix = self._push(tmp_path, stats)
        assert [(m["name"], m["phix_alignment_rate"]) for m in matrix] == [
            ("Lane 1", 4.84),
            ("Lane 2", 4.97),
        ]
        assert {m["run_outcome"] for m in matrix} == {"OutcomeStopped"}

    def test_corrupt_aviti_run_stats_keeps_the_other_values(self, tmp_path):
        matrix = self._push(tmp_path, "{not json")
        assert [m["name"] for m in matrix] == ["Lane 1", "Lane 2"]
        assert all("phix_alignment_rate" not in m for m in matrix)
        assert all(m["read_1"] == 90.0 for m in matrix)
        assert {m["run_outcome"] for m in matrix} == {"OutcomeStopped"}
