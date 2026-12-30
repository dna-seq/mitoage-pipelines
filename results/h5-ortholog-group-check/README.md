# H5 after the ortholog-folder fix: what moved

The rate covariation of mitochondrial and nuclear proteins, rerun by `slurm/h5-ortholog-group-check.sbatch` (job 6671678).
Read in `docs/HYPOTHESES.md`, H5.

| file | what it compares with the rerun |
| --- | --- |
| `comparison-website-table.txt` | the published table, the one on the website. **Read this one.** Both runs use the same tree |
| `comparison.txt` | an exploratory run of 2026-11-13 on another tree. The job was given that folder by mistake, so its "published" columns are not the published table, and its "108 of 162" should read 108 of 108 |

The two runs differ in more than the fix: the fix changed the species (62 to 56, 54 shared), and the rerun aligned with
one thread where the published run used four.
