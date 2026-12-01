# Data policy

This project uses only public data, published methods, and my own time and equipment. It contains no material from any employer or client.

1. **No row-level data in this repository, on OSF, or in any cloud service.** Patient- or sample-level files stay in the local data folder set in `config/paths.yml`. That folder must sit outside cloud-synced locations such as OneDrive, Dropbox or Google Drive. The code checks this and stops if it isn't.
2. **Aggregate results only.** Tables and figures show counts, rates, estimates and confidence intervals. They never show individual records.
3. **Small cells are suppressed.** Any count from 1 to 10, and any statistic computed from fewer than 11 people, is shown as "<11" or left out. Use `suppress_small_cells()` (Python or R) on every table before it is saved to `outputs/`.
4. **Each dataset's own terms come first.** The terms for every dataset used are recorded in `docs/provenance_log.md`, with the date they were read. Where a dataset's terms are stricter than this policy, they win. For example, the AACR Project GENIE terms forbid redistribution and any attempt to identify participants.
5. **Credit the sources** exactly as each provider asks (see `docs/provenance_log.md`).
6. **Automated tests and examples use synthetic data only** (`fixtures/`).
