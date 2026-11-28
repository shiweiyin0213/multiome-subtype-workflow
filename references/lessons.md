# Lessons and pitfalls (read before interpreting anything)

General lessons from running this workflow on real single-nucleus multiome data. No dataset-specific values here.

## Data and depth
- **Agreement can be highest in the worst nuclei.** When several annotation methods agree most often in the shallowest nuclei,
  the agreement reflects shared ambient RNA, not identity. Always report agreement next to a depth column.
- **"No PC correlates with depth" is not "no depth effect".** Check neighbours (clumping ratio) and run the sweep-vs-floor comparison.
- **Ambient RNA survives CellBender.** Panels of abundant cell types (haemoglobin, myelin genes, neuronal genes) can be detected in
  a large share of deep nuclei of every class. Estimate each panel's ambient floor across clusters before calling a lineage.
- **Two QC regimes must not share a denominator.** A group-level QC (whole clusters dropped) and a per-nucleus QC give different
  "pass" sets; say which one each number uses.
- **Adult or low-quality libraries can lose almost every candidate at subtype QC.** If a group cannot reach the stability rule at any
  resolution, report "no stable substructure at n = ..." and use reference mapping for that group instead of de novo clustering.

## Clustering and naming
- Name groups by a marker rule written down before naming (e.g. the top conserved panel genes), not by what a paper calls them.
- Stable clusters can sit on a continuum. Stability says the split is reproducible, the shape test says whether there is a gap.
- A borderline merge (DE counts right at the threshold) must be reported with what a slightly different threshold would give.
- Small candidate subgroups that differ "in degree, not kind" (same genes at different detection rates) are not subtypes.

## Literature
- Check what each cited paper actually reported, from the paper itself, before writing "X did not define subtypes" or "first".
- A preprint re-analysing a public dataset that you also used to select your cells is not independent evidence for your groups.
- Write the comparison table as: what we found | reported before? | where. Then a one-sentence verdict.

## ATAC
- A peak-matrix promoter table can make positive controls fail: promoters without a called peak become missing, not zero.
  Count cut sites from the fragment files instead.
- Single-gene coverage tracks at low depth go the "wrong" way for some genes even when the programme test is clear.
  Use them as supplementary illustration, never as the evidence; do not choose only the loci that look right.
- Pooled pseudobulk normalisation (all cuts summed) weights the deepest nuclei and the longest genes; per-nucleus, per-gene
  normalisation (as in the programme test) is the version that matches the statistics.
- Peak-level tests on a few dozen nuclei usually find nothing after correction; that is low power, not absence.

## Reports and figures
- **Figure slots can silently hold the wrong image** when files from two reports share names (fig8.png in both). The report builder
  refuses duplicate images and warns on same-name files; still open figure_manifest.tsv and compare each legend with its image.
- Copy every number into the text from a saved table; never retype it.
- Keep the same colour for the same group in every figure.
- Plain language first: a question / answer / how-sure table at the top beats a dense summary paragraph.
- Run the humanizer skill over the prose before sending (no em dashes, no "not X but Y", no inflated words).

## Cluster (HPC) practice
- Write outputs under the work/scratch filesystem, never the home directory (quota, and some clusters purge it).
- Keep heavy raw files (BAMs, fragment files) on the cluster; bring back count matrices and tables only.
- Pre-filter fragment files to the cells you need once (awk on barcodes) and reuse the subset for tracks.
- Lock files / `.complete` markers make reruns idempotent; check them before resubmitting.
