# Changelog

## [1.13.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.12.0...v1.13.0) (2026-12-17)


### Features

* **email:** list PhiX apart from unknown barcodes (Aviti and Illumina) ([#380](https://github.com/maxplanck-ie/dissectBCL/issues/380)) ([4c7065c](https://github.com/maxplanck-ie/dissectBCL/commit/4c7065c3761aae628a81f49f40e4fb90b08df847))
* **email:** show project number and bare genome build in samples table ([#377](https://github.com/maxplanck-ie/dissectBCL/issues/377)) ([33a6894](https://github.com/maxplanck-ie/dissectBCL/commit/33a689479b772a963b922e04f4467ab138a864a6))
* force lane split when lanes mix scATAC and non-scATAC ([#374](https://github.com/maxplanck-ie/dissectBCL/issues/374)) ([e691746](https://github.com/maxplanck-ie/dissectBCL/commit/e6917460465892b16131bda8348809bd75f2c89e))


### Bug Fixes

* avoid UnboundLocalError in parseSS_aviti when splitting without Parkour data ([#375](https://github.com/maxplanck-ie/dissectBCL/issues/375)) ([5fabc00](https://github.com/maxplanck-ie/dissectBCL/commit/5fabc00b4d0ce1ebda52db662348883440fdb2d3))

## [1.12.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.11.4...v1.12.0) (2026-11-23)


### Features

* **fakeNews:** send AVITI PhiX alignment rate and run outcome ([#372](https://github.com/maxplanck-ie/dissectBCL/issues/372)) ([6625f41](https://github.com/maxplanck-ie/dissectBCL/commit/6625f41bc75b5728912f74c9f48035d08375b13f))
* send AVITI and Illumina run metadata with the lane statistics ([#371](https://github.com/maxplanck-ie/dissectBCL/issues/371)) ([fb7d185](https://github.com/maxplanck-ie/dissectBCL/commit/fb7d1859d1a4520998580146e57a423ce4bc345e))

## [1.11.4](https://github.com/maxplanck-ie/dissectBCL/compare/v1.11.3...v1.11.4) (2026-11-01)


### Documentation

* explain when to force lane split and where the mask comes from ([#364](https://github.com/maxplanck-ie/dissectBCL/issues/364)) ([8e9872c](https://github.com/maxplanck-ie/dissectBCL/commit/8e9872c51fe826368030c4656e6678ae7a449b29))

## [1.11.3](https://github.com/maxplanck-ie/dissectBCL/compare/v1.11.2...v1.11.3) (2026-11-01)


### Bug Fixes

* **aviti:** demux on P7 only when all samples share one P5; record hand-edited RunManifest in logs ([#365](https://github.com/maxplanck-ie/dissectBCL/issues/365)) ([f31e584](https://github.com/maxplanck-ie/dissectBCL/commit/f31e584842b74ceebf8c9729ff69023eca5c7413))

## [1.11.2](https://github.com/maxplanck-ie/dissectBCL/compare/v1.11.1...v1.11.2) (2026-11-01)


### Bug Fixes

* mail and exit cleanly on a manifest without a Project column, and say a restart is needed ([#366](https://github.com/maxplanck-ie/dissectBCL/issues/366)) ([b4a937f](https://github.com/maxplanck-ie/dissectBCL/commit/b4a937f25411f4086681c0b630c1eb5daa3a18c6))

## [1.11.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.11.0...v1.11.1) (2026-10-27)


### Documentation

* document lane splitting decision and --forcelanesplit ([#361](https://github.com/maxplanck-ie/dissectBCL/issues/361)) ([96f333f](https://github.com/maxplanck-ie/dissectBCL/commit/96f333fc8a85ee217513799a440534114d2fcf32))

## [1.11.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.10.1...v1.11.0) (2026-10-22)


### Features

* honour PI deliver_to overrides from internal_pis dict & fix: recognize deliver_to keys as internal PIs in wd40 rel & fix: extend deliver_to membership check to shipFiles and emailProjectFinished ([#294](https://github.com/maxplanck-ie/dissectBCL/issues/294)) ([8ba3b76](https://github.com/maxplanck-ie/dissectBCL/commit/8ba3b76e72b47927d4b9f96995d0282b52d8edb0))

## [1.10.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.10.0...v1.10.1) (2026-10-22)


### Bug Fixes

* fixing --outdir parameter for FastQC ([#357](https://github.com/maxplanck-ie/dissectBCL/issues/357)) ([b7bbc7b](https://github.com/maxplanck-ie/dissectBCL/commit/b7bbc7b9ea7974d2651bb0815ca547b0d3969d1b))

## [1.10.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.9.1...v1.10.0) (2026-10-02)


### Features

* add forced project shipping and email delivery ([#354](https://github.com/maxplanck-ie/dissectBCL/issues/354)) ([c70b308](https://github.com/maxplanck-ie/dissectBCL/commit/c70b3088efb5ae6e670e08dce501a3fae975d07a))

## [1.9.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.9.0...v1.9.1) (2026-09-28)


### Bug Fixes

* **fex:** reliable large-archive uploads to FEX ([#351](https://github.com/maxplanck-ie/dissectBCL/issues/351)) ([df077fa](https://github.com/maxplanck-ie/dissectBCL/commit/df077fa96f45d7f560a0581193f53fcea7dbae96))

## [1.9.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.8.1...v1.9.0) (2026-09-22)


### Features

* add wd40 fex subcommand for RO-Crate upload to FEX ([#349](https://github.com/maxplanck-ie/dissectBCL/issues/349)) ([1ee792b](https://github.com/maxplanck-ie/dissectBCL/commit/1ee792b774ba41446e24dbc1eff76bdfe7090e9e))

## [1.8.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.8.0...v1.8.1) (2026-09-17)


### Bug Fixes

* **dissect:** back off and retry a flowcell stuck making no progress ([#345](https://github.com/maxplanck-ie/dissectBCL/issues/345)) ([695ef84](https://github.com/maxplanck-ie/dissectBCL/commit/695ef844a49869e62f89ca86d859c8ea20d29dc8))

## [1.8.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.7.0...v1.8.0) (2026-09-17)


### Features

* **fakeNews:** throttle repeated mailHome emails ([#343](https://github.com/maxplanck-ie/dissectBCL/issues/343)) ([2a09724](https://github.com/maxplanck-ie/dissectBCL/commit/2a0972496dcc9473d114beff5131429f3a2ed824))

## [1.7.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.6.1...v1.7.0) (2026-09-15)


### Features

* **wd40:** add reset subcommand to strip outLane back to samplesheet ([#341](https://github.com/maxplanck-ie/dissectBCL/issues/341)) ([1a829d1](https://github.com/maxplanck-ie/dissectBCL/commit/1a829d1238af337255a596eecc5666e8c28eeaca))

## [1.6.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.6.0...v1.6.1) (2026-09-14)


### Bug Fixes

* **flowcell:** correct mkdir typo + test: cover flowCellClass.demux ([#338](https://github.com/maxplanck-ie/dissectBCL/issues/338)) ([69bce1c](https://github.com/maxplanck-ie/dissectBCL/commit/69bce1c6c430e3e941db50bdefae625134754751))

## [1.6.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.5.0...v1.6.0) (2026-09-11)


### Features

* report live git version and gate on uncommitted config files ([#327](https://github.com/maxplanck-ie/dissectBCL/issues/327)) ([5587886](https://github.com/maxplanck-ie/dissectBCL/commit/5587886db724df2453db0da56a27c4bfb0b138a8))

## [1.5.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.4.2...v1.5.0) (2026-09-08)


### Features

* add automatic Extended re-screening for high-unclassified samples ([#319](https://github.com/maxplanck-ie/dissectBCL/issues/319)) ([f568e9d](https://github.com/maxplanck-ie/dissectBCL/commit/f568e9d460e6b0e4676c260ea66b74f8cda13e77))

## [1.4.2](https://github.com/maxplanck-ie/dissectBCL/compare/v1.4.1...v1.4.2) (2026-09-02)


### Bug Fixes

* populate Index Info barcodes for Aviti MultiQC reports ([#322](https://github.com/maxplanck-ie/dissectBCL/issues/322)) ([ff2b591](https://github.com/maxplanck-ie/dissectBCL/commit/ff2b5915fb3fbc632ba748c7832b9680c8e6e594))

## [1.4.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.4.0...v1.4.1) (2026-08-31)


### Bug Fixes

* route Aviti MultiQC reports to their machine's own facility folder ([#320](https://github.com/maxplanck-ie/dissectBCL/issues/320)) ([0bc76e8](https://github.com/maxplanck-ie/dissectBCL/commit/0bc76e8c0021eddcfd87311cc13894e9b14504a6))

## [1.4.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.5...v1.4.0) (2026-08-26)


### Features

* add Arabidopsis thaliana to kraken contaminome screen ([6f261b1](https://github.com/maxplanck-ie/dissectBCL/commit/6f261b1628cce51089f37e30c0aadac995b014d8))

## [1.3.5](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.4...v1.3.5) (2026-08-24)


### Bug Fixes

* match splitFastq's actual .metrics output for OptDup stats ([#312](https://github.com/maxplanck-ie/dissectBCL/issues/312)) ([5fa339a](https://github.com/maxplanck-ie/dissectBCL/commit/5fa339a95fb9b4246637fb6f8588cdafd63d1165))

## [1.3.4](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.3...v1.3.4) (2026-08-24)


### Bug Fixes

* stream fastq files in chunks when computing md5sums ([#313](https://github.com/maxplanck-ie/dissectBCL/issues/313)) ([947c7dc](https://github.com/maxplanck-ie/dissectBCL/commit/947c7dcf4260b32cdba198fe37a5f431769a9425))

## [1.3.3](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.2...v1.3.3) (2026-08-21)


### Bug Fixes

* nest Aviti output/logs under the matching serial-ID subdir ([#309](https://github.com/maxplanck-ie/dissectBCL/issues/309)) ([87cf8f4](https://github.com/maxplanck-ie/dissectBCL/commit/87cf8f4fb50f0ccfa12e96908146879afb6da035))

## [1.3.2](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.1...v1.3.2) (2026-08-21)


### Bug Fixes

* create logfile parent dir before logging.basicConfig ([#308](https://github.com/maxplanck-ie/dissectBCL/issues/308)) ([2fd1b57](https://github.com/maxplanck-ie/dissectBCL/commit/2fd1b57f4962fb1b37f09995e1e24d59bab8901a))

## [1.3.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.3.0...v1.3.1) (2026-08-20)


### Bug Fixes

* chgrp mismatched files during wd40 rel release ([#306](https://github.com/maxplanck-ie/dissectBCL/issues/306)) ([27e0b8b](https://github.com/maxplanck-ie/dissectBCL/commit/27e0b8be827c25477c2e384745461c30dbb0f749))

## [1.3.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.2.2...v1.3.0) (2026-08-20)


### Features

* isolate per-project shipping failures in shipFiles() & fix: skip already-completed lanes in fakenews() ([#304](https://github.com/maxplanck-ie/dissectBCL/issues/304)) ([3ea2838](https://github.com/maxplanck-ie/dissectBCL/commit/3ea2838623bd9b9fa9926749f19a5514743e00ea))

## [1.2.2](https://github.com/maxplanck-ie/dissectBCL/compare/v1.2.1...v1.2.2) (2026-08-13)


### Bug Fixes

* resolve splitFastq via explicit config path instead of PATH lookup ([#302](https://github.com/maxplanck-ie/dissectBCL/issues/302)) ([146cc53](https://github.com/maxplanck-ie/dissectBCL/commit/146cc53f8d46ca04b5666a271eff2f9e1a7b1ee8))

## [1.2.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.2.0...v1.2.1) (2026-08-12)


### Bug Fixes

* correct splitFastq argument order in clumpify postmux step ([#300](https://github.com/maxplanck-ie/dissectBCL/issues/300)) ([bd01846](https://github.com/maxplanck-ie/dissectBCL/commit/bd018465dff639987453f1275f743f2d4d554462))

## [1.2.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.1.0...v1.2.0) (2026-08-10)


### Features

* honor -s/--sequencer for the whole polling loop, split Dirs config per platform, and fix Aviti Parkour-merge bugs ([#297](https://github.com/maxplanck-ie/dissectBCL/issues/297)) ([f429f33](https://github.com/maxplanck-ie/dissectBCL/commit/f429f331b1a16ab6a708124c714872c4a900bb9a))

## [1.1.0](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.5...v1.1.0) (2026-07-28)


### Features

* ship RO-Crate zip via FEX, replace static PI list, add fastq File entities ([#292](https://github.com/maxplanck-ie/dissectBCL/issues/292)) ([a94e0b9](https://github.com/maxplanck-ie/dissectBCL/commit/a94e0b9168c0756bc284bc006135d5cb57cdba34))

## [1.0.5](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.4...v1.0.5) (2026-07-28)


### Bug Fixes

* add git conda dep and exclude free-threaded python builds ([#288](https://github.com/maxplanck-ie/dissectBCL/issues/288)) ([bac10c8](https://github.com/maxplanck-ie/dissectBCL/commit/bac10c8dc26c1b0d89d0c5afb178191546144bb0))

## [1.0.4](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.3...v1.0.4) (2026-07-27)


### Bug Fixes

* AVITI undetermined-indices bugs in summary emails and Parkour push ([#282](https://github.com/maxplanck-ie/dissectBCL/issues/282)) ([7631332](https://github.com/maxplanck-ie/dissectBCL/commit/7631332f48c273568c322c432e368014a5f7993c))

## [1.0.3](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.2...v1.0.3) (2026-07-27)


### Bug Fixes

* clear error for emailProjectFinished on externally-fexed projects ([#279](https://github.com/maxplanck-ie/dissectBCL/issues/279)) ([6d17cc9](https://github.com/maxplanck-ie/dissectBCL/commit/6d17cc93d9385987eb0b15617fa2f98eda03d319))
* track postmux rename/kraken flags per-project instead of per-lane ([#277](https://github.com/maxplanck-ie/dissectBCL/issues/277)) ([95e9d11](https://github.com/maxplanck-ie/dissectBCL/commit/95e9d112c0c6f6f046033cc398105b0f0319bff1))

## [1.0.2](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.1...v1.0.2) (2026-06-22)


### Documentation

* addressing [#267](https://github.com/maxplanck-ie/dissectBCL/issues/267) in some way at least. ([#272](https://github.com/maxplanck-ie/dissectBCL/issues/272)) ([3aaec9e](https://github.com/maxplanck-ie/dissectBCL/commit/3aaec9ed7212686bd464aad8b2a4add1664fa8c1))

## [1.0.1](https://github.com/maxplanck-ie/dissectBCL/compare/v1.0.0...v1.0.1) (2026-06-18)


### Bug Fixes

* lane data type change and forceLaneSplit ([#269](https://github.com/maxplanck-ie/dissectBCL/issues/269)) ([ea0a37f](https://github.com/maxplanck-ie/dissectBCL/commit/ea0a37f4f19ec87b8bbfb606800f3c477af5932e))

## [1.0.0](https://github.com/maxplanck-ie/dissectBCL/compare/v0.7.0...v1.0.0) (2026-06-10)


### ⚠ BREAKING CHANGES

* Aviti pipeline won't start when OutcomeFailed in  ([#263](https://github.com/maxplanck-ie/dissectBCL/issues/263))

### Bug Fixes

* 1+2 lane specifications, type checking ([00a88ee](https://github.com/maxplanck-ie/dissectBCL/commit/00a88ee33d04a97651144b1e98507cceaa7d4ed1))
* allow illumina sheets to have lanes encoded with '1+2' ([#266](https://github.com/maxplanck-ie/dissectBCL/issues/266)) ([00a88ee](https://github.com/maxplanck-ie/dissectBCL/commit/00a88ee33d04a97651144b1e98507cceaa7d4ed1))
* Aviti pipeline won't start when OutcomeFailed in  ([#263](https://github.com/maxplanck-ie/dissectBCL/issues/263)) ([63bbd0a](https://github.com/maxplanck-ie/dissectBCL/commit/63bbd0a40bd6f1fc61ede4dec911f6aa6bb422cb))
* lane type str, because of Lane type 1+2 ([00a88ee](https://github.com/maxplanck-ie/dissectBCL/commit/00a88ee33d04a97651144b1e98507cceaa7d4ed1))
* typo self.succesfullrun to self.successfulrun and changed python… ([#259](https://github.com/maxplanck-ie/dissectBCL/issues/259)) ([b3f278a](https://github.com/maxplanck-ie/dissectBCL/commit/b3f278a85ab2ec5b8b38b18f29c4469d9b36736d))

## [0.7.0](https://github.com/maxplanck-ie/dissectBCL/compare/v0.6.1...v0.7.0) (2025-12-16)


### Features

* force lane split ([#257](https://github.com/maxplanck-ie/dissectBCL/issues/257)) ([f4abf34](https://github.com/maxplanck-ie/dissectBCL/commit/f4abf34175ee84bf96428cf96e862d7acf257bdf))

## [0.6.1](https://github.com/maxplanck-ie/dissectBCL/compare/v0.6.0...v0.6.1) (2025-12-09)


### Bug Fixes

* aviti run name ([#255](https://github.com/maxplanck-ie/dissectBCL/issues/255)) ([8902836](https://github.com/maxplanck-ie/dissectBCL/commit/8902836b3f1b5d8750011cd03cd4803265c1fc4c))

## [0.6.0](https://github.com/maxplanck-ie/dissectBCL/compare/v0.5.1...v0.6.0) (2025-10-09)


### Features

* Reorganized statistics into specific sample folders. ([ebece39](https://github.com/maxplanck-ie/dissectBCL/commit/ebece39cdb6694bae31a8c0faf5bd2c2a98ebbe5))
* Reorganized statistics into specific sample folders. ([07d51ef](https://github.com/maxplanck-ie/dissectBCL/commit/07d51efe76a0756d5f504bd831254beb1a2865cd))
* scATAC, dual index, lanesplitting support for AVITI ([#250](https://github.com/maxplanck-ie/dissectBCL/issues/250)) ([ebece39](https://github.com/maxplanck-ie/dissectBCL/commit/ebece39cdb6694bae31a8c0faf5bd2c2a98ebbe5))
* scATAC, dual index, lanesplitting support for AVITI ([#250](https://github.com/maxplanck-ie/dissectBCL/issues/250)) ([07d51ef](https://github.com/maxplanck-ie/dissectBCL/commit/07d51efe76a0756d5f504bd831254beb1a2865cd))


### Bug Fixes

* updated optical duplicate parameters for Aviti. ([ebece39](https://github.com/maxplanck-ie/dissectBCL/commit/ebece39cdb6694bae31a8c0faf5bd2c2a98ebbe5))
* updated optical duplicate parameters for Aviti. ([07d51ef](https://github.com/maxplanck-ie/dissectBCL/commit/07d51efe76a0756d5f504bd831254beb1a2865cd))
* Updated SAMBA integration for Aviti. ([ebece39](https://github.com/maxplanck-ie/dissectBCL/commit/ebece39cdb6694bae31a8c0faf5bd2c2a98ebbe5))
* Updated SAMBA integration for Aviti. ([07d51ef](https://github.com/maxplanck-ie/dissectBCL/commit/07d51efe76a0756d5f504bd831254beb1a2865cd))

## [0.5.1](https://github.com/maxplanck-ie/dissectBCL/compare/v0.5.0...v0.5.1) (2025-10-07)


### Bug Fixes

* release wd40 for double digit seq_dir ints ([#248](https://github.com/maxplanck-ie/dissectBCL/issues/248)) ([0b42642](https://github.com/maxplanck-ie/dissectBCL/commit/0b4264246e43cb5f9393260a236cbb7713b2f851))

## [0.5.0](https://github.com/maxplanck-ie/dissectBCL/compare/v0.4.2...v0.5.0) (2025-10-06)


### Features

* try release please ([#246](https://github.com/maxplanck-ie/dissectBCL/issues/246)) ([51f66fd](https://github.com/maxplanck-ie/dissectBCL/commit/51f66fd07a72b21c6d9879b7f64f0c5a1f34aa7d))
