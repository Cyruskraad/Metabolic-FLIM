# Source snapshot

The MATLAB files in this directory retain their source-relative paths from the
working project. This is intentional: several scripts derive input and output
locations from `mfilename('fullpath')`.

The modular candidate includes the two small paired examples documented in
`FLIM_Pipeline/README.md`. The remaining raw-data population and trained model
binaries are not included. Recreate the required sibling layout locally, or
update the corresponding configuration values before running another analysis.

`Matlab_Codes/` and the older standalone resolution-specific scripts are
historical source snapshots, not the active modular CLI. Their output names and
redox formulas preserve their original conventions; use `FLIM_Pipeline/` for
the current NAD(P)H/FAD ORR contract.
