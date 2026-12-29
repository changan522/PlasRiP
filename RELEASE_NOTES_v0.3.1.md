# PlasRiP v0.3.1

This maintenance release fixes identifier handling, cache reuse and error reporting in v0.3.0.

## Changes

- The supplied Conda environment uses Python 3.11. Modules that use ABRicate require 1.0.1.
- Summary tables preserve dots and leading zeros in IDs. Batch commands reject duplicate output IDs and separate cached results by input and settings.
- Enabled scans distinguish command failures from successful scans with no hits. Empty hit tables retain their column headers.
- The analysis commands report sample failures through their exit status. If an MPC member comparison fails to run, PlasRiP now reports a failed assignment. Successful comparisons retain the existing decision rules.
- The installation check reports missing dependencies, missing model resources and errors in a configured reference database.

## Compatibility

The model weights, command-line options, analytical defaults and output columns are unchanged. The reference database remains [v3.0](https://github.com/changan522/PlasRiP/releases/tag/database-v3.0) (schema 2.0) and is distributed separately.

## Distribution

The Conda package is available as `plasrip=0.3.1` on the `changan522` channel. The GitHub release assets are `plasrip-0.3.1-py3-none-any.whl` and `plasrip-0.3.1-py3-none-any.whl.sha256`. See the [README](https://github.com/changan522/PlasRiP/blob/v0.3.1/README.md#installation) for installation instructions.
