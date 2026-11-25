# Is each recording one participant? (Section III-A and Note S1 of the manuscript)

Read-only checks of the released files of UFFCSData (commit `b5128e681786b81501d269a73e860d57c495d0aa`). Run them from
this folder with the repository root as argument:

```bash
cd audit/unit
python unit_check.py ../..     # links the 35 recordings to the raw archive; writes unit_check_recordings.csv
python unit_check2.py ../..     # overlaps in time and gaps between recordings
python unit_check3.py ../..     # duplicated telemetry between sessions
python unit_check4.py ../..     # session-by-session match with Table 4 of Porcino et al. (2022); writes unit_check_table4_match.csv
```

`pipeline/81_rec_identity.py` reads `unit_check_recordings.csv` and `unit_check_table4_match.csv` and writes
`outputs/tables/T_rec_identity.csv`, from which the manuscript reads every number of this check. The creators' counts
(thesis, ICEC 2021, Entertainment Computing 2022) are constants of step 81, each with its source.
