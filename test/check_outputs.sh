#!/usr/bin/env bash
# Check that a finished run produced the expected outputs.
#   bash test/check_outputs.sh [<output folder>] [<sample sheet>]
# Defaults: the test run (test/data/output, test/Sample_info_test.txt).
set -uo pipefail
cd "$(dirname "$0")/.."
out=${1:-test/data/output}
sheet=${2:-test/Sample_info_test.txt}
fail=0
ok()  { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; fail=1; }
nonempty() { if [ -s "$1" ]; then ok "$1"; else bad "$1 is missing or empty"; fi; }

samples=$(python -c "import sys; sys.path.insert(0, '.'); from samplesheet import read_sample_sheet as r
print(' '.join(s.name for s in r('$sheet').samples))")
groups=$(python -c "import sys; sys.path.insert(0, '.'); from samplesheet import read_sample_sheet as r
print(' '.join(r('$sheet').pureclip_groups))")

echo "Per sample:"
for s in $samples; do
    nonempty "$out/bam/$s.duprm.bam"
    nonempty "$out/bigwig/$s.plus.bw"
    nonempty "$out/bigwig/$s.minus.bw"
done
echo "Peak calling:"
for g in $groups; do
    nonempty "$out/peaks/PureCLIP.$g.crosslink_sites.bed"
    nonempty "$out/peaks/PureCLIP.$g.crosslink_regions.bed"
done
echo "QC:"
qc="$out/quality_reports"
nonempty "$qc/multiqc_report.html"
nonempty "$qc/gene_counts.csv"
for s in $samples; do
    grep -q "$s" "$qc/multiqc_report.html" 2>/dev/null && ok "MultiQC lists $s" || bad "MultiQC does not list $s"
done
nonempty "$out/pipeline_info/version.txt"

if [ $fail -eq 0 ]; then echo "All checks passed."; else echo "Some checks FAILED."; fi
exit $fail
