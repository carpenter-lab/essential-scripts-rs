# Changelog

## [1.3.1](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.3.0...v1.3.1) (2026-12-18)


### Bug Fixes

* unify column types across mismatched aggregate inputs ([#82](https://github.com/carpenter-lab/essential-scripts-rs/issues/82)) ([d2b66e7](https://github.com/carpenter-lab/essential-scripts-rs/commit/d2b66e7975737136613043d43fd31ce729c9ee27))

## [1.3.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.2.0...v1.3.0) (2026-11-14)


### Features

* add subcommands for run-gliph, run-tcr-dist, and tcr-match ([#67](https://github.com/carpenter-lab/essential-scripts-rs/issues/67)) ([57be412](https://github.com/carpenter-lab/essential-scripts-rs/commit/57be412b4e2ae42bb16e2e9e152ab6a638b20406))
* implement TCRMatch ([57be412](https://github.com/carpenter-lab/essential-scripts-rs/commit/57be412b4e2ae42bb16e2e9e152ab6a638b20406))
* **tcr-align:** score TCR alignment groups in parallel ([#72](https://github.com/carpenter-lab/essential-scripts-rs/issues/72)) ([effc5a7](https://github.com/carpenter-lab/essential-scripts-rs/commit/effc5a7892317c26f35332417acada901e767010))


### Bug Fixes

* also error if CDR3b is "" in input file ([57be412](https://github.com/carpenter-lab/essential-scripts-rs/commit/57be412b4e2ae42bb16e2e9e152ab6a638b20406))
* **deps:** update zip to 9.0.5 ([#65](https://github.com/carpenter-lab/essential-scripts-rs/issues/65)) ([538bd55](https://github.com/carpenter-lab/essential-scripts-rs/commit/538bd554e1c4c6aff289f6f25530e9db22f6d876))
* **tcr-align:** keep index in scoring ([57be412](https://github.com/carpenter-lab/essential-scripts-rs/commit/57be412b4e2ae42bb16e2e9e152ab6a638b20406))


### Performance Improvements

* parallelize TCR alignment scoring and reuse query profiles ([#73](https://github.com/carpenter-lab/essential-scripts-rs/issues/73)) ([ee688fb](https://github.com/carpenter-lab/essential-scripts-rs/commit/ee688fb8f0c9f51a4e9bf5ca244e4422d9401452))
* **tcrmatch:** add exact-safe fast prefilter, streamed output and progress bar ([#71](https://github.com/carpenter-lab/essential-scripts-rs/issues/71)) ([96c318d](https://github.com/carpenter-lab/essential-scripts-rs/commit/96c318d6139c459fc2f62610c4c99ac73acc5c33))

## [1.2.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.1.0...v1.2.0) (2026-10-13)


### Features

* add support for zip file type in content type detection ([c1b67f1](https://github.com/carpenter-lab/essential-scripts-rs/commit/c1b67f1d2fb9edbabeff46d18cf1a1a51e4edc14))

## [1.1.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.0.2...v1.1.0) (2026-09-01)


### Features

* new upload to Dryad subcommand ([#51](https://github.com/carpenter-lab/essential-scripts-rs/issues/51)) ([4fd1bad](https://github.com/carpenter-lab/essential-scripts-rs/commit/4fd1bad7c1b3999090e0e9adbbb7078ebcfd36e6))

## [1.0.2](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.0.1...v1.0.2) (2026-07-24)


### Bug Fixes

* include sample number when parsing FastQ Files ([#40](https://github.com/carpenter-lab/essential-scripts-rs/issues/40)) ([a1908a8](https://github.com/carpenter-lab/essential-scripts-rs/commit/a1908a863d6aaf23bdece583c01ea25a3ec37665))

## [1.0.1](https://github.com/carpenter-lab/essential-scripts-rs/compare/v1.0.0...v1.0.1) (2026-07-17)


### Bug Fixes

* support copying the count matrix tar.gz file if the MarketMatrix is compressed ([27c790e](https://github.com/carpenter-lab/essential-scripts-rs/commit/27c790e6a36a1902c18930f7c0adcf19a0e25a08))

## [1.0.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.5.1...v1.0.0) (2026-07-16)


### ⚠ BREAKING CHANGES

* modularize TCR alignment functionality ([#36](https://github.com/carpenter-lab/essential-scripts-rs/issues/36))

### Features

* add subcommand to prepare FastQ files for submission to GEO ([b88f3cb](https://github.com/carpenter-lab/essential-scripts-rs/commit/b88f3cb58ac5203405f38fe20b3cbefb6ecc56d8))
* modularize TCR alignment functionality ([#36](https://github.com/carpenter-lab/essential-scripts-rs/issues/36)) ([d14df35](https://github.com/carpenter-lab/essential-scripts-rs/commit/d14df356223098e56435e76b8f69a93cbd5ed414))


### Bug Fixes

* correct type conversion in slice method for data_row_start ([b1eea69](https://github.com/carpenter-lab/essential-scripts-rs/commit/b1eea69bf4559e156fbc0c495dd0c3f528484e85))

## [0.5.1](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.5.0...v0.5.1) (2026-05-15)


### Bug Fixes

* print an empty plot if no features are found ([94476a9](https://github.com/carpenter-lab/essential-scripts-rs/commit/94476a94c91ac1e31413637f96c10d99315984ea))
* Type mismatch [E0308] expected `&cairo::context::Context`, but found `&cairo::context::Context` ([461f61c](https://github.com/carpenter-lab/essential-scripts-rs/commit/461f61c5a93e6fa969f25a68de4f1e650bb727da))

## [0.5.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.4.0...v0.5.0) (2026-05-13)


### Features

* enhance Enrichr API integration with improved error handling and response parsing ([2027714](https://github.com/carpenter-lab/essential-scripts-rs/commit/2027714a69f7c1ab6e58177481d35b5098cfe3e9))


### Bug Fixes

* return -1 if there is only 1 TCR alpha value in group for alignment score v background ([b32e48e](https://github.com/carpenter-lab/essential-scripts-rs/commit/b32e48e90fc187f6ac832a8975ba2a59f4bcde52))

## [0.4.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.3.0...v0.4.0) (2026-05-13)


### Features

* add Enrichr API integration for enrichment analysis and result visualization ([0bf8a15](https://github.com/carpenter-lab/essential-scripts-rs/commit/0bf8a159db9c929efdde056009e9b18e8ecb051d))

## [0.3.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.2.0...v0.3.0) (2026-04-23)


### Features

* add copy_cellranger_outs command and improve error handling ([#17](https://github.com/carpenter-lab/essential-scripts-rs/issues/17)) ([d0f2f25](https://github.com/carpenter-lab/essential-scripts-rs/commit/d0f2f25a215686cc9ec6b108727a675537c9283a))
* **cli:** add feature flag for terminal sizing in help ([30ec41e](https://github.com/carpenter-lab/essential-scripts-rs/commit/30ec41e68a9dd9272f1fe328d17a083361bcd266))
* **cli:** update output file argument to have a default value of "-" for better usability ([7639419](https://github.com/carpenter-lab/essential-scripts-rs/commit/7639419585a6f348a6c983e1569737f7fe288ebe))
* **split:** enhance CDR3 sequence splitting with gene schema resolution and optional grouping ([8899ce2](https://github.com/carpenter-lab/essential-scripts-rs/commit/8899ce2e87300eb92819307495a9199666880c03))


### Bug Fixes

* **dataframe:** enable keeping nulls in explode options for improved data handling ([dcb4fe6](https://github.com/carpenter-lab/essential-scripts-rs/commit/dcb4fe698afc1af2bc97112691f94f0d0843a191))
* update explode options to handle nulls and empty values with updated polars crate ([b63f9c2](https://github.com/carpenter-lab/essential-scripts-rs/commit/b63f9c2c42d67898ff306f685faa4cf096dcf61d))

## [0.2.0](https://github.com/carpenter-lab/essential-scripts-rs/compare/v0.1.0...v0.2.0) (2026-02-06)


### Features

* add command to copy cellranger outputs ([#7](https://github.com/carpenter-lab/essential-scripts-rs/issues/7)) ([8d7b91d](https://github.com/carpenter-lab/essential-scripts-rs/commit/8d7b91de3f7059a591cd1dbb28e569c315b18275))
* implement TCR alignment scoring command with Parasail integration ([#5](https://github.com/carpenter-lab/essential-scripts-rs/issues/5)) ([773919c](https://github.com/carpenter-lab/essential-scripts-rs/commit/773919c2a6444a51e565a03be0d7336979994ce3))
* **plate-reader:** enhance data processing with stride-based flattening and improved output handling ([5ca621b](https://github.com/carpenter-lab/essential-scripts-rs/commit/5ca621bcbff11b67885320241ffef73f3062dc6f))

## 0.1.0 (2025-12-10)


### Features

* add a command to copy results from a Cell Ranger pipestance ([#2](https://github.com/carpenter-lab/essential-scripts-rs/issues/2)) ([8a02ece](https://github.com/carpenter-lab/essential-scripts-rs/commit/8a02ece582e317559bec0b82068fe5d5b3175d74))
* **aggregate:** enhance TCR aggregation with alpha chain support and error handling ([c0f2754](https://github.com/carpenter-lab/essential-scripts-rs/commit/c0f27548bfc9634c47dc8492004b17525f735498))
* **aggregate:** filter out null and empty values in `CDR3b` column during processing ([5eef3fa](https://github.com/carpenter-lab/essential-scripts-rs/commit/5eef3fa1dd8542595397693341d95bff8fa93d72))
* **cli:** add customizable column name for splitting in `split_sample_id` ([2e90042](https://github.com/carpenter-lab/essential-scripts-rs/commit/2e900426ddeb095f1a8202654fb45d19a27b5a01))
* **cli:** setup initial CLI commands with Clap ([fd005ec](https://github.com/carpenter-lab/essential-scripts-rs/commit/fd005ecf25a901b5fa6e2489237420bcefcad7c7))
* **io:** add functionality to write DataFrame or LazyFrame to CSV or stdout ([fd005ec](https://github.com/carpenter-lab/essential-scripts-rs/commit/fd005ecf25a901b5fa6e2489237420bcefcad7c7))
* **io:** add support for multi-format output and simplify error handling ([e8df7b8](https://github.com/carpenter-lab/essential-scripts-rs/commit/e8df7b86dd49fe3e4ea3450c8d4d78c27e25518a))
* **plate_reader:** add placeholder handling for plate reader data reformatting ([fd005ec](https://github.com/carpenter-lab/essential-scripts-rs/commit/fd005ecf25a901b5fa6e2489237420bcefcad7c7))


### Bug Fixes

* ComputeError(ErrString("CSV format does not support nested data")) when running `split_sample_id` ([2e90042](https://github.com/carpenter-lab/essential-scripts-rs/commit/2e900426ddeb095f1a8202654fb45d19a27b5a01))


### Performance Improvements

* **aggregate:** improve performance with streaming and maintain input order ([5eef3fa](https://github.com/carpenter-lab/essential-scripts-rs/commit/5eef3fa1dd8542595397693341d95bff8fa93d72))
