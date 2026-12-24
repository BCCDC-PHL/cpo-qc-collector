# cpo-qc-collector
Collect QC data from Carbapenemase-Producing Organism (CPO) genomic analyses, for loading into the [BCCDC-PHL/cpo-qc-site](https://github.com/BCCDC-PHL/cpo-qc-site).

# Installation

# Usage
Start the tool as follows:

```bash
cpo-qc-collector --config config.json
```

See the Configuration section of this document for details on preparing a configuration file.

More detailed logs can be produced by controlling the log level using the `--log-level` flag:

```bash
cpo-qc-collector --config config.json --log-level debug
```

# Configuration
This tool takes a single config file, in JSON format, with the following structure:

```json
{
    "analysis_by_run_dir": "/path/to/analysis_by_run",
    "excluded_runs_list": "/path/to/excluded_runs.csv",
    "known_species_list": "/path/to/known_species.csv",
    "scan_interval_seconds": 3600,
    "output_dir": "/path/to/output/data"
}
```

# Logging
This tool outputs [structured logs](https://www.honeycomb.io/blog/structured-logging-and-your-team/) in [JSON Lines](https://jsonlines.org/) format:

Every log line should include the fields:

- `timestamp`
- `level`
- `module`
- `function_name`
- `line_num`
- `message`

...and the contents of the `message` key will be a JSON object that includes at `event_type`. The remaining keys inside the `message` will vary by event type.

```json
{"timestamp": "2022-09-22T11:32:52.287", "level": "INFO", "module": "core", "function_name": "scan", "line_num": 56, "message": {"event_type": "scan_start"}}
```

## Log files

By default, logs are written to stderr. To write them to a file instead, use the `--log-file` flag:

```
cpo-qc-collector --config config.json --log-file logs/cpo-qc-collector.log.jsonl
```

The log file is appended to (not overwritten) when the tool is restarted, and it's rotated at midnight.
Each rotated log is named with the date it covers (eg. `cpo-qc-collector.log.jsonl.2026-10-05`).
The last 90 rotated logs are kept, and older ones are deleted. This can be changed with `--log-retention-days` (use `0` to keep all of them).

## Running as a service

[`systemd/cpo-qc-collector.service`](systemd/cpo-qc-collector.service) runs the collector as a systemd user service. Check the paths in it, then install and start it:

```
mkdir -p ~/.config/systemd/user
cp systemd/cpo-qc-collector.service ~/.config/systemd/user/
systemctl --user daemon-reload
systemctl --user enable cpo-qc-collector
systemctl --user restart cpo-qc-collector
```

For the service to run while the user isn't logged in, lingering must be enabled for the user (`loginctl enable-linger`).

If the service fails before it can write to its log file (eg. because of a wrong path), `systemctl --user status cpo-qc-collector` shows the exit status.
Run the `ExecStart` command by hand to see the error.
