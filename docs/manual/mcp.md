# MCP server

`apoe-wgs mcp` is a Model Context Protocol server over standard input and output (JSON-RPC 2.0,
one message per line), so that Claude and other agents can run apoe-wgs and read what it did. It
shows the same data as the result files and the run log, never other data. It works only on this
computer: it starts apoe-wgs itself as a child process and reads files; nothing goes over the
network. The only changing action is `run_cancel`.

Example configuration of an MCP client:

```json
{"mcpServers": {"apoe-wgs": {"command": "/path/to/apoe-wgs", "args": ["mcp"]}}}
```

## run_start

Starts a run. `inputs` (two FASTQ, one FASTQ, or one BAM/CRAM), `prefix`, optional `threads`,
`reference` (CRAM) and `trace`. Returns `run_id`, `prefix` and the log path.

## run_status

State (running, finished, failed, cancelled; for a prefix without run_id: finished, failed,
running or interrupted), last step, last progress event with time left, error and end event.

## run_cancel

Stops a run this server started. Partial files stay; the log ends without `end_run`.

## result_read

PREFIX.json; with `site` (rs429358 or rs7412) only that site.

## log_read

Events of PREFIX.log.jsonl filtered by `kind`, `step`, `contains` and `after_seq`, at most `limit`
(default 200, the last ones).

## explain

All decisions and trace events of one subject (`APOE`, `phase`, or an rsID, also of a rare variant) with a one-line
summary each, the errors of the run, and the matching part of the result.

## version

Version and commit, the schemas, and the built-in panel with its sizes.

## Resources

The manual pages (`apoe-wgs://manual/NAME`) and the result and log files of the runs started by
this server (`file://`).
