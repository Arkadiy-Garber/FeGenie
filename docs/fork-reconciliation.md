# Academic and MAB FeGenie reconciliation

Reviewed bases:

- Academic `master`: `8efc74cabfd09680050e35b4deafc5db33e381fb`
- MAB `master`: `29db9c691bb08ba973f1fec9721ba7421eb8aa30`
- Common ancestor: `5ec9156d2ed14c9b9c3ebc6f7d9b1cf0008855f3`

The academic branch had six unique commits and MAB had seven. Most of that history
concerned the same files. At the branch tips, 13 file paths differed; the HMM model
files, alignments, reference sequences, and bundled test archive were identical.

| Area | Difference | Resolution |
| --- | --- | --- |
| HMM cutoffs | MAB repaired the 24 mismatched model names in both library copies. | Keep the repaired names, unchanged score values, validation and decimal HMMER thresholds. All 216 installed model files are searched. |
| Resource paths | Academic added environment-based HMM paths and script-relative R paths; MAB then fixed startup, help and symlink handling. | Keep the complete MAB resource resolver: environment overrides, script-relative defaults, real-path symlink resolution, help before validation, and no path-discovery temporary files. |
| Heatmap CSV | MAB removed the extra comma that shifted non-BAM gene-count columns. | Preserve the MAB correction. |
| Preprocessing cleanup | Academic commented out a cleanup block; MAB enabled it. Both still used broad wildcard deletion in another code path. | Keep cleanup by default, restrict deletion to named outputs, and add `--keep_intermediates` to retain preprocessing evidence for debugging. Final reports and BAM-specific CSVs are preserved. |
| Installation | Academic updated the README; MAB repaired the actual R/Conda installers and package sources. | Keep the repaired installers and HTTPS URLs. Document both clone locations and use the academic URL in the main examples. |
| README and credits | Academic improved wording and acknowledged Michelle Hallenbeck; those edits were absent from MAB. | Restore the academic structure, wording and all contributor credits alongside the current installation and cutoff guidance. |
| Regression checks | MAB added Python/shell tests and base-R installer checks in CI. | Retain those checks and add cleanup tests covering final reports, unrelated files, retained evidence and output paths containing spaces. |
| Test archive | Commit history showed an archive addition in MAB. | No content change is required: both branch tips contain the identical archive. |

The reconciliation commit has both reviewed branch tips as parents. Merge this
branch with a merge commit in each repository to preserve that shared history.
Squashing can preserve file contents but discards the history reconciliation.
Review differences again if either target branch advances before merging.

## Validation and limits

Run `python3 -m unittest discover -s tests -v` and
`Rscript tests/test_r_installer.R`. The Python search-stage test checks 216 HMMER
invocations using a simulated HMMER process interface. Installer tests simulate
package availability and installation failures. Command-line tests also regenerate
raw and normalized heatmap CSVs from saved results and check their column alignment.
These checks do not constitute a
full Conda/CRAN package installation or an end-to-end genome analysis.

Restored searches can change biological results. In particular, the existing HasD
cutoff has not been recalibrated for specificity. This reconciliation does not
change model sequences or claim to resolve the other upstream biological and
dataset-specific reports. The unmerged academic PR #55 is not merged wholesale.
