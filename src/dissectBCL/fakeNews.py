import csv
import datetime
import hashlib
import json
import logging
import shutil
import smtplib
import sys
import tempfile
import time
from contextlib import contextmanager
from email.mime.multipart import MIMEMultipart
from email.mime.text import MIMEText
from pathlib import Path
from xml.etree.ElementTree import ParseError

import interop
import numpy as np
import pandas as pd
import requests
import ruamel.yaml

from dissectBCL.misc import (
    fetchLatestSeqDir,
    fexUpload,
    getDiskSpace,
    getVersion,
    isInternalPI,
    joinLis,
    matchOptdupsReqs,
    projectPI,
    sendMqcReports,
    stripRights,
    umlautDestroyer,
)


def parseAvitiRunParameters(run_params_path: Path) -> dict:
    """
    Parse AVITI RunParameters.json for run metadata.
    Returns dict with available fields; missing keys are omitted.
    """
    with open(run_params_path) as f:
        data = json.load(f)

    result = {}
    adv = data.get("AdvancedSettings")
    if not isinstance(adv, dict):
        adv = {}
    # PolonyDensity lives under AdvancedSettings; absent on standard-density runs
    if adv.get("PolonyDensity") is not None:
        result["polony_density"] = adv["PolonyDensity"]

    # PMG shift: top-level ShiftPMGBy (older runs) or AdvancedSettings.ShiftPmgBy
    if data.get("ShiftPMGBy") is not None:
        result["pmg_shift"] = data["ShiftPMGBy"]
    elif adv.get("ShiftPmgBy") is not None:
        result["pmg_shift"] = adv["ShiftPmgBy"]
    if adv.get("CustomRecipeName") is not None:
        # machine value carries the recipe file extension, e.g. "...StdAmp.rec"
        result["custom_recipe"] = str(adv["CustomRecipeName"]).removesuffix(".rec")
    if adv.get("OccupancyScore") is not None:
        result["occupancy_score"] = adv["OccupancyScore"]

    # Sequencer side: "SideA" / "SideB" -> "A" / "B"
    if isinstance(data.get("Side"), str):
        result["sequencer_side"] = data["Side"].replace("Side", "")

    return result


def parseAvitiLoadingFormat(manifest_path: Path) -> str | None:
    """
    Lane loading format from the sample Lane column of RunManifest.csv.
    "1+2" = one pool loaded across both lanes; "1" or "2" = that lane has its own pool.
    Returns None when the manifest has no usable sample lanes.
    """
    lanes = set()
    inSamples = False
    header = None
    with open(manifest_path, newline="") as f:
        for row in csv.reader(f):
            if not row:
                continue
            if row[0].startswith("["):
                inSamples = row[0] == "[SAMPLES]"
                header = None
            elif inSamples and header is None:
                header = row
            elif inSamples and "Lane" in header and len(row) == len(header):
                lanes.add(row[header.index("Lane")].strip())
    if not lanes:
        return None
    if "1+2" in lanes:
        return "1 pool"
    return "2 pools" if {"1", "2"} <= lanes else "1 pool"


def parseAvitiRunOutcome(uploaded_path: Path) -> str | None:
    """
    Parse the run outcome from the instrument's RunUploaded.json in the run folder.

    Returns OutcomeCompleted, OutcomeStopped or OutcomeFailed, None if absent.
    """
    with open(uploaded_path) as f:
        return json.load(f).get("outcome") or None


def parseAvitiPhixByLane(stats_path: Path) -> dict:
    """
    Parse the PhiX alignment rate (percent, read 1) per lane from AvitiRunStats.json
    in the run folder. Returns {lane number: rate}.

    LaneStats[].Lane is 0 for every entry in production runs, so the list order is the
    lane order (checked against the bases2fastq lane yields of 45 dual-lane runs);
    a run that does fill in Lane is mapped by that number.
    """
    with open(stats_path) as f:
        laneStats = json.load(f)["LaneStats"]
    byOrder = all(not int(ls.get("Lane") or 0) for ls in laneStats)
    result = {}
    for i, ls in enumerate(laneStats):
        with _salvage(f"AvitiRunStats.json lane entry {i + 1}"):
            rate = ls["Reads"][0]["PhiXAlignmentRate"]
            if rate is not None:
                result[i + 1 if byOrder else int(ls["Lane"])] = float(rate)
    return result


def parseIlluminaRunParameters(run_params_path: Path) -> dict:
    """
    Parse Illumina RunParameters.xml for run metadata.
    Returns dict with available fields; missing keys are omitted.
    """
    import xml.etree.ElementTree as ET

    if not run_params_path.exists():
        return {}
    tree = ET.parse(run_params_path)
    root = tree.getroot()

    result = {}

    # WorkflowType: NovaSeqXp -> XP, NovaSeqStandard -> Standard
    for elem in root.iter():
        if elem.tag == "WorkflowType":
            wf = elem.text
            if wf == "NovaSeqXp":
                result["lane_loading_format"] = "XP"
            elif wf == "NovaSeqStandard":
                result["lane_loading_format"] = "Standard"
            elif wf:
                # Unknown value - preserve raw value
                result["lane_loading_format"] = wf
            break

    return result


# Errors a missing or malformed stats file raises; they cost only the values read from it.
_SALVAGE = (
    IndexError,
    KeyError,
    ValueError,
    OSError,
    RuntimeError,
    csv.Error,
    ParseError,
)


@contextmanager
def _salvage(what):
    """A broken stats source costs only the values read from it; log and carry on."""
    try:
        yield
    except _SALVAGE as e:
        logging.warning(f"fakenews - {what} unreadable, skipped: {e!r}")


def readOneValue(iop_df, lane, col):
    """First read-1 value of an interop summary column for a lane, None if absent or NaN."""
    if iop_df is None or col not in iop_df.columns:
        return None
    vals = iop_df[(iop_df["ReadNumber"] == 1) & (iop_df["Lane"] == lane)][col].values
    if len(vals) == 0 or pd.isna(vals[0]):
        return None
    return float(vals[0])


def pullParkour(flowcellID, config, aviti):
    """
    Look for the flowcell/lane in parkour for the analysis type.
    The flowcell ID is of form (for illumina):
     - 210608_A00931_0309_BHCCMWDRXY
     - 211105_M01358_0001_000000000-JTYPH
    we need "HCCMWDRXY" or "JTYPH" for the request.

    For Aviti, the flowcellID is of the form:
     - 20250708_AV251009_installpv-sidea-av251009-08072025
    We need here "installpv-sidea-av251009-08072025" for the request.
    """
    logging.info(f"pullParkour - received flowcellID {flowcellID}")
    if aviti:
        FID = flowcellID.split("_")[-1]
    else:
        FID = flowcellID.split("_")[3][1::]
        if "-" in FID:
            FID = FID.split("-")[1]
    logging.info(f"Pulling parkour for with flowcell {flowcellID} using FID {FID}")
    d = {"flowcell_id": FID}
    res = requests.get(
        config["parkour"]["URL"] + "/api/analysis_list/analysis_list/",
        auth=(config["parkour"]["user"], config["parkour"]["password"]),
        params=d,
        verify=config["parkour"]["cert"],
    )
    if res.status_code == 200:
        logging.info("parkour API code 200")
        """
        res.json() returns nested dict
        {
            project:
                sampleID:
                [
                    name,
                    analysisType,
                    protocol,
                    genome,
                    indexType,
                    depth
                ]
        }
        We flatten it and return.
        """
        flatLis = []
        for project in res.json():
            for sample in res.json()[project]:
                flatLis.append(
                    [umlautDestroyer(project), sample] + res.json()[project][sample]
                )
        parkourDF = pd.DataFrame(flatLis)
        parkourDF.columns = [
            "Sample_Project",
            "Sample_ID",
            "Sample_Name",
            "Analysis_Type",
            "Description",
            "Organism",
            "indexType",
            "reqDepth",
        ]
        # Sanitize sample names.
        parkourDF["Sample_Name"] = parkourDF["Sample_Name"].apply(
            lambda x: umlautDestroyer(x)
        )
        # parkour lists requested in millions.
        parkourDF["reqDepth"] = parkourDF["reqDepth"] * 1000000
        # Some exceptions where there is a ' in the description..
        parkourDF["Description"] = parkourDF["Description"].str.replace(
            r"[\’,]", "", regex=True
        )
        return parkourDF
    _msg = f"Parkour pull failed with query {d} and response {res.status_code}"
    logging.critical(_msg)
    mailHome(flowcellID, _msg, config, toCore=True, fatal=True)
    sys.exit(1)


def pushParkour(
    flowcellID, sampleSheet, config, flowcellBase, sequencer, outBaseDir=None
):
    # pushing out the 'Run statistics in parkour'.
    """
    we need:
     - R1 > Q30 %
     - R2 > Q30 % (if available)
     - clusterPF (%)
     - name (== laneStr)
     - undetermined_indices (%)
     - reads_pf (M)

    Example of the stats to push:
    {"reads_pf": 427034272.0,
    "undetermined_indices": 3.26,
    "read_1": 86.5,
    "read_2": 84.0,
    "cluster_pf": 85.16,
    "name": "Lane 1"},
    {"reads_pf": 444281760.0,
    "undetermined_indices": 15.72,
    "read_1": 91.14,
    "read_2": 89.36,
    "cluster_pf": 89.91,
    "name": "Lane 2"}
    """
    if sequencer != "aviti":
        # Parse interop. A broken run folder costs the interop values only.
        iop_df = None
        with _salvage("interop summary"):
            iop_df = pd.DataFrame(
                interop.summary(interop.read(str(flowcellBase)), "Lane")
            )

        # Parse RunParameters.xml once for run-level metadata
        illumina_run_params = {}
        with _salvage("RunParameters.xml"):
            illumina_run_params = parseIlluminaRunParameters(
                Path(flowcellBase) / "RunParameters.xml"
            )

        FID = flowcellID
        if "-" in FID:
            FID = FID.split("-")[1]
        d = {}
        d["flowcell_id"] = FID
        laneDict = {}
        for outLane in sampleSheet.ssDic:
            # Quality_Metrics.csv contains all the info we need.
            qMetPath = Path(
                config["Dirs"]["outputDir_illumina"],
                outLane,
                "Reports",
                "Quality_Metrics.csv",
            )
            try:
                qdf = pd.read_csv(qMetPath)
                lanes = list(qdf["Lane"].unique())
            except _SALVAGE as e:
                logging.warning(
                    f"fakenews - {outLane}: {qMetPath} unreadable, lanes skipped: {e!r}"
                )
                continue
            # If a flowcell is split, qMetPath contains only Lane 1 e.g.
            # If not, all lanes sit in qdf
            # Anyhow, iterating and filling will capture all we need.
            for lane in lanes:
                subdf = qdf[qdf["Lane"] == lane]
                laneStr = f"Lane {lane}"
                laneDict[laneStr] = {}
                # reads PF.
                if iop_df is not None:
                    with _salvage(f"{laneStr} reads_pf"):
                        readsPF = iop_df[
                            (iop_df["ReadNumber"] == 1) & (iop_df["Lane"] == lane)
                        ]["Reads Pf"].values
                        # For some reason under 1+2 lane specifications, readsPF is returned as an np.ndarray ?
                        if isinstance(readsPF, np.ndarray):
                            readsPF = readsPF[0]
                        logging.info(f"lane {lane}, reads PF = {float(readsPF)}")
                        laneDict[laneStr]["reads_pf"] = float(readsPF)
                # Interop summary values (read 1); a missing column or NaN is omitted
                for key, col, scale in (
                    ("percent_occupied", "% Occupied", 1),
                    ("gb_yield", "Projected Yield G", 1),
                    ("phix_alignment_rate", "% Aligned", 100),
                    ("percent_pf", "% Pf", 1),
                ):
                    val = readOneValue(iop_df, lane, col)
                    if val is not None:
                        laneDict[laneStr][key] = round(val * scale, 2)
                subUnd = subdf[subdf["SampleID"] == "Undetermined"]
                # a lane dir without Undetermined rows: unknown, not 0 %
                with _salvage(f"{laneStr} undetermined_indices"):
                    if not subUnd.empty:
                        laneDict[laneStr]["undetermined_indices"] = round(
                            subUnd["YieldQ30"].sum() / subdf["YieldQ30"].sum() * 100,
                            2,
                        )
                with _salvage(f"{laneStr} read_N"):
                    Q30Dic = (
                        subdf[subdf["SampleID"] != "Undetermined"]
                        .groupby("ReadNumber")["% Q30"]
                        .mean()
                        .to_dict()
                    )
                    for read in Q30Dic:
                        if "I" not in str(read):
                            readStr = f"read_{read}"
                            laneDict[laneStr][readStr] = round(Q30Dic[read] * 100, 2)
                with _salvage(f"{laneStr} cluster_pf"):
                    laneDict[laneStr]["cluster_pf"] = round(
                        subdf[subdf["SampleID"] != "Undetermined"]["YieldQ30"].sum()
                        / subdf[subdf["SampleID"] != "Undetermined"]["Yield"].sum()
                        * 100,
                        2,
                    )
                laneDict[laneStr]["name"] = laneStr
                # Add Illumina run metadata from RunParameters.xml (duplicated per lane)
                laneDict[laneStr].update(illumina_run_params)
    else:
        FID = flowcellID.split("_")[-1]
        d = {}
        d["flowcell_id"] = FID
        laneDict = {}

        # Parse RunParameters.json, RunManifest.csv, RunUploaded.json and
        # AvitiRunStats.json once for run-level metadata
        aviti_run_params = {}
        phix_by_lane = {}
        if flowcellBase is not None:
            rp_path = Path(flowcellBase) / "RunParameters.json"
            if rp_path.exists():
                with _salvage("RunParameters.json"):
                    aviti_run_params = parseAvitiRunParameters(rp_path)
            rm_path = Path(flowcellBase) / "RunManifest.csv"
            if rm_path.exists():
                with _salvage("RunManifest.csv"):
                    loading = parseAvitiLoadingFormat(rm_path)
                    if loading:
                        aviti_run_params["lane_loading_format"] = loading
            outcome_path = Path(flowcellBase) / "RunUploaded.json"
            if outcome_path.exists():
                with _salvage("RunUploaded.json"):
                    outcome = parseAvitiRunOutcome(outcome_path)
                    if outcome:
                        aviti_run_params["run_outcome"] = outcome
            stats_path = Path(flowcellBase) / "AvitiRunStats.json"
            if stats_path.exists():
                with _salvage("AvitiRunStats.json"):
                    phix_by_lane = parseAvitiPhixByLane(stats_path)

        for outLane in sampleSheet.ssDic:
            try:
                with open(Path(outBaseDir, outLane, "RunStats.json")) as f:
                    lanes = json.load(f)["Lanes"]
            except _SALVAGE as e:
                logging.warning(
                    f"fakenews - {outLane}: RunStats.json unreadable, lanes skipped: {e!r}"
                )
                continue
            for _lanedata in lanes:
                try:
                    laneStr = f"Lane {_lanedata['Lane']}"
                except _SALVAGE as e:
                    logging.warning(
                        f"fakenews - {outLane}: lane entry without a lane number skipped: {e!r}"
                    )
                    continue
                laneDict[laneStr] = {"name": laneStr}
                with _salvage(f"{laneStr} reads_pf"):
                    laneDict[laneStr]["reads_pf"] = float(_lanedata["NumPolonies"])
                with _salvage(f"{laneStr} read_1"):
                    laneDict[laneStr]["read_1"] = _lanedata["Reads"][0]["PercentQ30"]
                with _salvage(f"{laneStr} read_2"):
                    if len(_lanedata["Reads"]) > 1:
                        laneDict[laneStr]["read_2"] = _lanedata["Reads"][1][
                            "PercentQ30"
                        ]
                with _salvage(f"{laneStr} cluster_pf"):
                    laneDict[laneStr]["cluster_pf"] = _lanedata["PercentQ30"]
                # Add AVITI run metadata from RunParameters.json (duplicated per lane)
                laneDict[laneStr].update(aviti_run_params)
                with _salvage(f"{laneStr} phix_alignment_rate"):
                    rate = phix_by_lane.get(int(_lanedata["Lane"]))
                    if rate is not None:
                        laneDict[laneStr]["phix_alignment_rate"] = round(rate, 2)
                with _salvage(f"{laneStr} gb_yield"):
                    if _lanedata.get("TotalYield") is not None:
                        laneDict[laneStr]["gb_yield"] = round(
                            _lanedata["TotalYield"], 2
                        )
                # PercentAssignedReads is the % of reads ASSIGNED to samples,
                # so undetermined reads are the complement.
                with _salvage(f"{laneStr} undetermined_indices"):
                    laneDict[laneStr]["undetermined_indices"] = round(
                        100 - _lanedata["PercentAssignedReads"], 2
                    )

    d["matrix"] = json.dumps(list(laneDict.values()))
    logging.info(f"fakenews - pushParkour - Pushing FID with dic {FID} {d}")
    pushParkStat = requests.post(
        config.get("parkour", "URL") + "/api/run_statistics/upload/",
        auth=(config.get("parkour", "user"), config.get("parkour", "password")),
        data=d,
        verify=config["parkour"]["cert"],
    )
    logging.info(f"fakenews - ParkourPush - return {pushParkStat}")
    if pushParkStat.status_code != 200:
        # Stats push is best-effort: a Parkour hiccup here must not take the
        # pipeline down, unlike pullParkour's pre-demux metadata fetch.
        logging.warning("parkour API not 200!")
        mailHome(
            flowcellID,
            f"Parkour push failed: {pushParkStat.status_code}, data: {d}",
            config,
        )
    return pushParkStat


# Send at most this many emails silently before throttling kicks in: the
# first MAIL_SILENT_ATTEMPTS calls for a given subject go out normally
# (a one-off failure should still be reported promptly), then further
# calls for that same subject are suppressed until MAIL_COOLDOWN_SEC has
# passed since the last one actually sent. Keyed by subject, so a crash
# that repeats on every cron/resume cycle (missing dir, API down, a
# project stuck failing to ship, ...) can't flood the inbox.
MAIL_SILENT_ATTEMPTS = 5
MAIL_COOLDOWN_SEC = 6 * 3600
_MAIL_LOCK_DIR = Path(tempfile.gettempdir(), "dissectBCL_mail_locks")


def _mailLockPath(subject):
    return _MAIL_LOCK_DIR / f"{hashlib.md5(str(subject).encode()).hexdigest()}.json"


def _mailThrottled(subject):
    """
    Returns True if this subject's email should be suppressed. Tracks how
    many times mailHome has been called for this subject, and when one
    was last actually sent, in a small lockfile keyed by subject.
    """
    lockPath = _mailLockPath(subject)
    try:
        state = json.loads(lockPath.read_text())
    except (OSError, json.JSONDecodeError):
        state = {"attempts": 0, "mailedAt": None}
    now = time.time()
    state["attempts"] += 1
    if state["attempts"] <= MAIL_SILENT_ATTEMPTS:
        throttled = False
    else:
        throttled = (
            state["mailedAt"] is not None
            and now - state["mailedAt"] < MAIL_COOLDOWN_SEC
        )
    if not throttled:
        state["mailedAt"] = now
    _MAIL_LOCK_DIR.mkdir(parents=True, exist_ok=True)
    lockPath.write_text(json.dumps(state))
    if throttled:
        logging.info(
            f"mailHome - subject {subject!r} throttled "
            f"({state['attempts']} occurrences), not sending."
        )
    return throttled


# Appended to every mail sent with fatal=True: the caller exits right after
# mailing, and nothing restarts dissect, so a human has to.
RESTART_NOTICE = (
    "<p><b>The dissect process has stopped and will NOT restart by itself.</b> "
    "Once the issue is addressed, restart it manually.</p>"
)


def mailHome(subject, _html, config, toCore=False, fatal=False):
    # A fatal mail is the only signal that dissect stopped: never throttle it.
    if not fatal and _mailThrottled(subject):
        return
    mailer = MIMEMultipart("alternative")
    mailer["Subject"] = (
        f"[{config['communication']['subject']}] "
        f"[{getVersion('dissectBCL', config.get('software', 'git', fallback='git'))}] "
        + str(subject)
    )
    mailer["From"] = config["communication"]["fromAddress"]
    if toCore:
        mailer["To"] = config["communication"]["bioinfoCore"]
    else:
        mailer["To"] = config["communication"]["finishedTo"]
    configCommit = config.get("Internals", "configCommit", fallback="")
    if configCommit:
        _html += f"<p>Config file commit: {configCommit}</p>"
    if fatal:
        _html += RESTART_NOTICE
    email = MIMEText(_html, "html")
    mailer.attach(email)
    s = smtplib.SMTP(config["communication"]["host"])
    if toCore:
        s.sendmail(
            config["communication"]["fromAddress"],
            config["communication"]["bioinfoCore"],
            mailer.as_string(),
        )
    else:
        s.sendmail(
            config["communication"]["fromAddress"],
            config["communication"]["finishedTo"].split(", "),
            mailer.as_string(),
        )
    s.quit()


def shipFiles(outPath, config, forceProject=None, forcePI=None, enduserBase=None):
    transferStart = datetime.datetime.now()
    shipDic = {}
    failedProjects = []
    outLane = outPath.name
    if (forceProject is None) != (forcePI is None):
        raise ValueError("forceProject and forcePI must be provided together")
    forceProjectName = None
    # Get directories from outPath.
    for projectPath in outPath.glob("Project*"):
        project = projectPath.name
        if forceProject is not None:
            if not projectPath.is_dir():
                continue
            projectParts = project.split("_", 2)
            if len(projectParts) < 2 or projectParts[1] != forceProject:
                continue
            forceProjectName = project
        shipDic[project] = "No"
        logging.info(f"fakenews - Shipping {project}")
        try:
            PI = forcePI if forcePI is not None else projectPI(project)
            fqcPath = projectPath.with_name(
                project.replace("Project_", "FASTQC_Project_", 1)
            )
            if forcePI is not None or isInternalPI(config, PI):
                # Shipping
                fqc = fqcPath.name
                currentEnduserBase = enduserBase
                if currentEnduserBase is None:
                    currentEnduserBase = fetchLatestSeqDir(config, PI) / outLane
                logging.info(
                    f"fakenews - Found {PI}. Shipping internally to {currentEnduserBase}."
                )
                currentEnduserBase.mkdir(mode=0o750, exist_ok=True)
                replaceStatus = "Copied"
                if (currentEnduserBase / fqc).exists():
                    shutil.rmtree(currentEnduserBase / fqc)
                    replaceStatus = "Replaced"
                shutil.copytree(fqcPath, currentEnduserBase / fqc)
                if (currentEnduserBase / project).exists():
                    shutil.rmtree(currentEnduserBase / project)
                    replaceStatus = "Replaced"
                shutil.copytree(projectPath, currentEnduserBase / project)
                if forcePI is None:
                    stripRights(currentEnduserBase)
                else:
                    stripRights(currentEnduserBase / project)
                    stripRights(currentEnduserBase / fqc)
                shipDic[project] = [
                    replaceStatus,
                    f"{getDiskSpace(currentEnduserBase)[1]}GB free",
                ]
            else:
                if not config["Internals"].getboolean("fex"):
                    shipDic[project] = "Ignored( by config)"
                    logging.info(f"fakenews - {project} not fex uploaded by config.")
                else:
                    shipDic[project] = fexUpload(
                        outLane,
                        project,
                        config["communication"]["fromAddress"],
                        (projectPath, fqcPath),
                        config,
                    )
        except Exception as e:
            logging.critical(f"fakenews - Shipping {project} in {outLane} failed: {e}")
            mailHome(
                f"SHIPPING FAILED: {project} in {outLane}",
                f"Shipping {project} (in {outLane}) failed with: {e}\n"
                "Other projects in this outLane were still processed. This "
                "outLane will be retried on the next resume, since it has "
                "not been marked complete.",
                config,
            )
            shipDic[project] = {"status": "FAILED", "error": str(e)}
            failedProjects.append(project)
    if forcePI is None:
        sendMqcReports(outPath, config["Dirs"])
    elif forceProjectName is not None:
        sendMqcReports(outPath, config["Dirs"], forceProjectName)
    transferStop = datetime.datetime.now()
    transferTime = transferStop - transferStart
    return {
        "transfertime": transferTime,
        "shipDic": shipDic,
        "failedProjects": failedProjects,
    }


def organiseLogs(flowcell, sampleSheet):
    for outLane in sampleSheet.ssDic:
        logging.info(f"Populating log dir for {outLane}")
        _logDir = Path(flowcell.outBaseDir / outLane / "Logs")
        _logBCLDir = Path(_logDir / "BCLConvert")
        # move bclConvert logFiles.
        if not _logBCLDir.exists():
            _logBCLDir.mkdir()
            bclConvertFiles = [
                "Errors.log",
                "FastqComplete.txt",
                "Info.log",
                "Warnings.log",
            ]
            for mvFile in bclConvertFiles:
                shutil.move(_logDir / mvFile, _logBCLDir / mvFile)

        # Write out ssdf.
        sampleSheet.ssDic[outLane]["sampleSheet"].to_csv(
            _logDir / "sampleSheetdf.tsv", sep="\t"
        )

        # write out outLaneInfo.yaml
        dic0 = sampleSheet.ssDic[outLane]
        del dic0["sampleSheet"]
        yaml0 = ruamel.yaml.YAML()
        yaml0.indent(mapping=2, sequence=4, offset=2)
        outLaneInfo = _logDir / "outLaneInfo.yaml"
        with open(outLaneInfo, "w") as f:
            yaml0.dump(dic0, f)

        # write out config.ini
        dic1 = flowcell.asdict()
        flowcellConfig = _logDir / "config.ini"
        with open(flowcellConfig, "w") as f:
            dic1["config"].write(f)

        # write out flowcellInfo.yaml
        del dic1["config"]
        yaml1 = ruamel.yaml.YAML()
        yaml1.indent(mapping=2, sequence=4, offset=2)
        flowcellInfo = _logDir / "flowcellInfo.yaml"
        with open(flowcellInfo, "w") as f:
            yaml1.dump(dic1, f)


def buildContaminationDic(outPath, ssdf):
    """
    Reads each sample's primary kraken2 report (contaminomedb) and, when
    present, its extended screening report, under outPath.
    Returns {sampleID: [fraction, krakenOrg, parkourOrg, extendedOrg]}:
      - fraction: top-hit read count / total read count in the primary
        report (rounded to 2dp), or 'NA' for an empty (0-read) report.
      - krakenOrg: name of the primary report's top hit.
      - parkourOrg: the organism Parkour has on file for this sample.
      - extendedOrg: name of the extended screening report's top hit, or
        '' if this sample was never escalated (screening.needsEscalation
        was False, or the flowcell predates this feature).
    """
    sampleDiv = {}
    # NB: outPath.glob("*/*/*.rep") only matches files literally ending in
    # ".rep" -- the extended screening report uses a distinct
    # ".extended.krakenreport" suffix (see runExtended) specifically so it
    # is never matched here, and so it can never be mistaken for a primary
    # report by kraken()'s own "already screened" idempotency check either.
    for screen in outPath.glob("*/*/*.rep"):
        sampleID = screen.parts[-2].replace("Sample_", "")

        # samples with 0 reads still make an empty report.
        # hence the try / except.
        # Since the ['organism', 'substr', 'yamlstr'], 'nonetypes' are [None]
        try:
            parkourOrg = ssdf[ssdf["Sample_ID"] == sampleID]["Organism"].values[0][0]
        except TypeError:
            parkourOrg = "NA"
        try:
            screenDF = pd.read_csv(screen, sep="\t", header=None)
            # tophit == max in column 2.
            krakenOrg = screenDF.iloc[screenDF[2].idxmax()][5].replace(" ", "")
            fraction = round(screenDF[2].max() / screenDF[2].sum(), 2)
            extendedOrg = ""
            # screen.name always ends in ".rep" -- slice off just that
            # suffix rather than a global .replace() (see runExtended for
            # the same reasoning).
            extendedName = screen.name[: -len(".rep")] + ".extended.krakenreport"
            extendedReport = screen.with_name(extendedName)
            if extendedReport.exists():
                try:
                    extendedDF = pd.read_csv(extendedReport, sep="\t", header=None)
                    extendedOrg = extendedDF.iloc[extendedDF[2].idxmax()][5].replace(
                        " ", ""
                    )
                except pd.errors.EmptyDataError:
                    extendedOrg = "NA"
            sampleDiv[sampleID] = [fraction, krakenOrg, parkourOrg, extendedOrg]
        except pd.errors.EmptyDataError:
            sampleDiv[sampleID] = ["NA", "None", parkourOrg, ""]
    return sampleDiv


def getPhixBarcodes(config, sequencer):
    """PhiX control barcodes from [phix] in the config, as a list of tuples of
    index sequences. The key is 'aviti' or 'illumina'; each value is a comma
    separated list of pairs 'I1+I2' (a single index is just 'I1').
    No [phix] section or key means no barcode is treated as PhiX."""
    key = "aviti" if sequencer == "aviti" else "illumina"
    raw = config.get("phix", key, fallback="")
    return [
        tuple(i.strip() for i in pair.split("+"))
        for pair in raw.split(",")
        if pair.strip()
    ]


def isPhixBarcode(bcs, known):
    """True if the observed index sequences match one of the known PhiX
    barcodes. Same number of indices, same order and strand as in the config.
    Observed barcodes may be shorter or longer than the reference (e.g. 8 vs
    10 nt), so each index is compared by prefix."""
    return any(
        len(k) == len(bcs)
        and all(o.startswith(r) or r.startswith(o) for o, r in zip(bcs, k, strict=True))
        for k in known
    )


def splitPhixBarcodes(df, idxCols, readsCol, known):
    """Split a barcode table into the top 5 unassigned barcodes and the PhiX
    ones. Both are {"P7+P5": [reads in M, fraction]}; empty (NaN) indices
    are left out of the key."""
    mask = pd.Series(
        [
            isPhixBarcode([str(b) for b in row if pd.notna(b)], known)
            for row in df[idxCols].values
        ],
        index=df.index,
        dtype=bool,
    )

    def _bcDic(sub):
        return {
            joinLis([b for b in x if pd.notna(b)], joinStr="+"): [
                round(float(n) / 1000000, 2),
                perc,
            ]
            for x, n, perc in zip(
                sub[idxCols].values,
                sub[readsCol],
                sub["% of Unknown Barcodes"],
                strict=True,
            )
        }

    return _bcDic(df[~mask].head(5)), _bcDic(df[mask])


# outPath, initTime, flowcellID, ssDic, transferTime, exitStats, solPath
def gatherFinalMetrics(outLane, flowcell):
    logging.info(f"fakenews - gatherFinalMetrics - {outLane}")
    outPath = flowcell.outBaseDir / outLane
    ssDic = flowcell.sampleSheet.ssDic[outLane]
    ssdf = ssDic["sampleSheet"]
    barcodeMask = ssDic["mask"]
    mismatch = " ".join([i + ": " + str(j) for i, j in ssDic["mismatch"].items()])
    if flowcell.sequencer != "aviti":
        # Get undetermined
        muxDF = pd.read_csv(outPath / "Reports" / "Demultiplex_Stats.csv")
        totalReads = int(muxDF["# Reads"].sum())
        if len(muxDF[muxDF["SampleID"] == "Undetermined"]) == 1:
            undReads = int(
                muxDF[muxDF["SampleID"] == "Undetermined"]["# Reads"].iloc[0]
            )
        else:
            undDic = dict(
                muxDF[muxDF["SampleID"] == "Undetermined"][["Lane", "# Reads"]].values
            )
            undStr = ""
            for lane in undDic:
                undStr += f"Lane {lane}: {round(100 * undDic[lane] / totalReads, 2)}% {round(undDic[lane] / 1000000, 2)}M, "
                undReads = undStr[:-2]
        # topBarcodes: PhiX is reported apart. Top_Unknown_Barcodes.csv has
        # one block per lane, so sum reads per barcode over lanes, and
        # take the percentage of all undetermined reads.
        bcDF = pd.read_csv(outPath / "Reports" / "Top_Unknown_Barcodes.csv")
        idxCols = list(bcDF.filter(like="index", axis=1).columns)
        bcDF = (
            bcDF.groupby(idxCols, dropna=False, sort=False)["# Reads"]
            .sum()
            .reset_index()
            .sort_values("# Reads", ascending=False, kind="stable")
        )
        undTotal = muxDF[muxDF["SampleID"] == "Undetermined"]["# Reads"].sum()
        bcDF["% of Unknown Barcodes"] = bcDF["# Reads"] / undTotal
        BCDic, phixDic = splitPhixBarcodes(
            bcDF, idxCols, "# Reads", getPhixBarcodes(flowcell.config, "illumina")
        )
    else:
        # Aviti assigned
        with open(outPath / "RunStats.json") as f:
            _rundata = json.load(f)
        totalReads = _rundata["NumPolonies"]
        # PercentAssignedReads is the % of reads ASSIGNED to samples,
        # so undetermined reads are the complement.
        undReads = int(
            round((1 - _rundata["PercentAssignedReads"] / 100) * totalReads, 0)
        )
        # topBarcodes: known PhiX control barcodes are reported apart,
        # so the top 5 only holds truly unassigned barcodes.
        bcDF = pd.read_csv(outPath / "UnassignedSequences.csv")
        tot_und = bcDF["Count"].sum()
        bcDF["% of Unknown Barcodes"] = round((bcDF["Count"] / tot_und), 2)
        BCDic, phixDic = splitPhixBarcodes(
            bcDF,
            list(bcDF.filter(like="I", axis=1).columns),
            "Count",
            getPhixBarcodes(flowcell.config, "aviti"),
        )

    # runTime
    runTime = datetime.datetime.now() - flowcell.startTime
    # optDups
    optDups = []
    for opt in outPath.glob("*/*/*.metrics"):
        project = opt.parts[-3].replace("FASTQC_", "")
        sample = opt.name.replace(".metrics", "")
        sampleID = opt.parts[-2].replace("Sample_", "")
        with open(opt) as f:
            dups = f.read()
            dups = dups.strip().split()
            if float(dups[1]) != 0:
                optDups.append(
                    [
                        project,
                        sampleID,
                        sample,
                        round(100 * float(dups[0]) / float(dups[1]), 2),
                    ]
                )
            else:
                optDups.append([project, sampleID, sample, "NA"])
    IDprojectDic = pd.Series(
        ssdf["Sample_Project"].values, index=ssdf["Sample_ID"]
    ).to_dict()
    nameIDDic = pd.Series(ssdf["Sample_Name"].values, index=ssdf["Sample_ID"]).to_dict()
    for sampleID in nameIDDic:
        if not any(sampleID in sl for sl in optDups):
            optDups.append(
                [IDprojectDic[sampleID], sampleID, nameIDDic[sampleID], "NA"]
            )
    optDups = matchOptdupsReqs(optDups, ssdf)
    # Fetch organism and kraken (+ extended screening, if any) reports
    sampleDiv = buildContaminationDic(outPath, ssdf)

    return {
        "undetermined": undReads,
        "totalReads": totalReads,
        "topBarcodes": BCDic,
        "phixBarcodes": phixDic,
        "spaceFree_rap": getDiskSpace(outPath),
        "spaceFree_sol": getDiskSpace(flowcell.bclPath),
        "runTime": runTime,
        "optDup": optDups,
        "flowcellID": flowcell.flowcellID,
        "outLane": outLane,
        "contamination": sampleDiv,
        "mismatch": mismatch,
        "barcodeMask": barcodeMask,
        "transferTime": flowcell.transferTime,
        "exitStats": flowcell.exitStats,
        "P5RC": ssDic["P5RC"],
        "sequencer": flowcell.sequencer,
    }
