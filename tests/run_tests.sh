#!/usr/bin/env bash

# Check that PsiCLASS gives the same results for BAM and CRAM input.
# Needs samtools 1.x to make the CRAM files. Run "make" first.
# Usage: tests/run_tests.sh [PsiCLASS directory (default: the one containing this script)]

TESTS=$(cd "$(dirname "$0")" && pwd)
WD=$(cd "${1:-$TESTS/..}" && pwd)
SAMTOOLS=${SAMTOOLS:-samtools}
"$SAMTOOLS" --version > /dev/null || { echo "The tests need samtools 1.x. Set SAMTOOLS to its path." ; exit 1 ; }

T=$(mktemp -d)
trap 'chmod -R u+w "$T" 2>/dev/null ; rm -rf "$T"' EXIT
cd "$T" || exit 1

# Keep htslib from finding a reference anywhere but where a test puts it.
export REF_PATH=$T/no_such_dir
export REF_CACHE=$T/no_such_dir
unset XDG_CACHE_HOME

passed=0
failed=0
ok()
{
	if [ "$2" -eq 0 ] ; then echo "ok      $1" ; passed=$((passed + 1))
	else echo "FAILED  $1" ; failed=$((failed + 1)) ; fi
}

# same_results DIR1 DIR2: all the files but the logs are equal, except for the comment lines and paths.
same_results()
{
	local f
	for f in splice/psiclass_bam_0.raw_splice splice/psiclass_bam_1.raw_splice splice/psiclass_bam.trusted_splice \
		subexon/psiclass_subexon_0.out subexon/psiclass_subexon_1.out subexon/psiclass_subexon_combined.out \
		psiclass_sample_0.gtf psiclass_sample_1.gtf psiclass_vote.gtf
	do
		[ -s "$1/$f" ] || return 1
		cmp -s <(grep -v '^#' "$1/$f") <(grep -v '^#' "$2/$f") || return 1
	done
}

# stops DIR PATTERN ARGS...: psiclass fails, prints an error message with PATTERN, and writes no final result.
stops()
{
	local dir=$1 pattern=$2
	shift 2
	if "$WD/psiclass" -o "$dir/" "$@" > "$dir.log" 2>&1 ; then return 1 ; fi
	grep -q "^Error.*$pattern" "$dir.log" && [ ! -e "$dir/psiclass_vote.gtf" ]
}

for i in 1 2 ; do "$SAMTOOLS" view "$WD/example/s$i.bam" > s$i.sam || exit 1 ; done
perl "$TESTS/make_data.pl" . s1.sam s2.sam || exit 1
for i in 1 2
do
	"$SAMTOOLS" view --no-PG -b -o s$i.bam small_s$i.sam || exit 1
	"$SAMTOOLS" view --no-PG -C -T ref.fa -o s$i.cram small_s$i.sam || exit 1
	"$SAMTOOLS" view --no-PG -C -T ref.fa --output-fmt-option embed_ref=1 -o embed$i.cram small_s$i.sam || exit 1
done
mkdir genome
mv ref.fa genome/ref.fa # The CRAM headers now point to a file that does not exist.
rm -f ref.fa.fai
sed 's/A/C/g' genome/ref.fa > genome/wrong.fa
printf '>chrX\nACGT\n' > genome/other.fa
size=$(wc -c < s1.cram) ; head -c $((size / 2)) s1.cram > cut.cram
size=$(wc -c < s1.bam) ; head -c $((size / 2)) s1.bam > cut.bam
perl -e 'local $/; open my $f,"<","s1.bam" or die; binmode $f; my $d=<$f>; open my $o,">","noeof.bam" or die; binmode $o; print $o substr($d,0,length($d)-28);'
cp s1.cram cram_named.bam
echo "not an alignment file" > text.bam
printf '@r1\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n' > reads.fq
printf '>chr1\nACGTACGTACGTACGTACGTACGT\n' > seq.fa
printf '@HD\tVN:1.0\tSO:coordinate\n@SQ\tSN:chr2\tLN:300000\nread1\t0\tchr2\t100\t60\t25M100N25M\t*\t0\t0\t' > bad.sam
gzip -c small_s1.sam > s1.sam.gz
grep -v '^@' small_s1.sam > nohdr_s1.sam
gzip -c nohdr_s1.sam > nohdr_s1.sam.gz
# The second sample again, with its chromosomes in another order or with one more chromosome.
{ cat genome/ref.fa ; echo ">extra" ; sed -n 2p genome/ref.fa ; } > ref_extra.fa
awk '/^@SQ/ && !chr1 { chr1 = $0 ; next } { print } /^@SQ/ && chr1 { print chr1 }' small_s2.sam > swap.sam
awk '/^@SQ/ && !n++ { print "@SQ\tSN:extra\tLN:60" } { print }' small_s2.sam > extra.sam
for i in swap extra
do
	"$SAMTOOLS" view --no-PG -b -o $i.bam $i.sam || exit 1
	"$SAMTOOLS" view --no-PG -C -T ref_extra.fa -o $i.cram $i.sam || exit 1
done

### BAM
"$WD/psiclass" -b "$WD/example/s1.bam,$WD/example/s2.bam" -o example/ > example.log 2>&1
diff <(grep -v '^#' example/psiclass_vote.gtf | cut -f1,3-5,7) "$TESTS/expected_vote.tsv" > /dev/null
ok "BAM: example gives the expected transcripts" $?
"$WD/psiclass" -b s1.bam,s2.bam -o bam/ > bam.log 2>&1
diff <(grep -v '^#' bam/psiclass_vote.gtf | cut -f1,3-5,7) "$TESTS/expected_vote.tsv" > /dev/null
ok "BAM: small data gives the expected transcripts" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" small_s1.sam -a) && [ -n "$("$WD/junc" s1.bam -a)" ]
ok "SAM: junc gives the same junctions as for BAM" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" s1.sam.gz -a)
ok "SAM: compressed .sam.gz gives the same junctions as for BAM" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" <(cat small_s1.sam) -a)
ok "SAM: FIFO/process substitution gives the same junctions as for BAM" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" nohdr_s1.sam -a)
ok "SAM: headerless SAM still works in junc" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" <(cat nohdr_s1.sam) -a)
ok "SAM: headerless SAM from a pipe gives the same junctions as for BAM" $?
cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" nohdr_s1.sam.gz -a)
ok "SAM: compressed headerless SAM gives the same junctions as for BAM" $?
cmp -s <("$WD/junc" s1.bam --readIds 10) <("$WD/junc" - --readIds 10 < small_s1.sam) &&
	[ "$("$WD/junc" - --readIds 10 < small_s1.sam | wc -l)" -eq 10 ]
ok "SAM: junc - --readIds reads from stdin" $?

### CRAM
"$WD/psiclass" -b s1.cram,s2.cram --ref genome/ref.fa -p 2 --mateIdx 0 -o cram/ > cram.log 2>&1 && same_results bam cram
ok "CRAM: same results as BAM, with 2 threads and no .fai file" $?
[ "$(cat genome/ref.fa.fai 2>/dev/null)" = "$(printf 'chr1\t60\t6\t60\t61\nchr2\t300000\t73\t60\t61')" ] && [ "$(ls genome | wc -l)" -eq 4 ]
ok "CRAM: the .fai file is right, with no temporary files left" $?
if command -v bgzip > /dev/null 2>&1 ; then
	bgzip -c genome/ref.fa > genome/ref.fa.gz
	"$WD/junc" s1.cram -a --ref genome/ref.fa.gz > /dev/null 2>&1 && rm -f genome/ref.fa.gz.gzi &&
		cmp -s <("$WD/junc" s1.bam -a) <("$WD/junc" s1.cram -a --ref genome/ref.fa.gz)
	ok "CRAM: bgzipped reference rebuilds missing .gzi" $?
fi
mkdir ro_genome && cp genome/ref.fa ro_genome/ref.fa && chmod 555 ro_genome
"$WD/psiclass" -b s1.bam,s2.bam --ref ro_genome/ref.fa -o bam_roref/ > bam_roref.log 2>&1 && same_results bam bam_roref
ok "CRAM: --ref is not indexed for BAM-only input" $?
chmod 755 ro_genome
"$WD/psiclass" -b s1.bam,s2.cram --ref genome/ref.fa -o mix/ > mix.log 2>&1 && same_results bam mix
ok "CRAM: BAM and CRAM together" $?
printf 's1.cram\ns2.cram\n' > list
"$WD/psiclass" --lb list --ref genome/ref.fa -o lb/ > lb.log 2>&1 && same_results bam lb
ok "CRAM: --lb" $?
"$WD/psiclass" -b embed1.cram,embed2.cram -o embed/ > embed.log 2>&1 && same_results bam embed
ok "CRAM: embedded reference, without --ref" $?
"$WD/psiclass" -b cram_named.bam,s2.cram --ref genome/ref.fa -o named/ > named.log 2>&1 && same_results bam named
ok "CRAM: the file name does not matter" $?

list=""
for ((i = 0 ; i < 60 ; ++i)) ; do list="$list -b s$((i % 2 + 1)).cram" ; done
mkdir many
(ulimit -S -n 64 ; "$WD/classes" -p 4 --ref genome/ref.fa $list -s bam/subexon/psiclass_subexon_combined.out -o many/x) > many.log 2>&1 &&
	cmp -s <(grep -v '^#' many/x_sample_59.gtf) <(grep -v '^#' many/x_sample_1.gtf) && [ -s many/x_sample_59.gtf ]
ok "CRAM: more samples than the limit on open files" $?
mkdir many_shared
(ulimit -S -n 140 && ulimit -H -n 140 && "$WD/classes" -p 4 --ref genome/ref.fa $list -s bam/subexon/psiclass_subexon_combined.out -o many_shared/x) > many_shared.log 2>&1 &&
	cmp -s <(grep -v '^#' many_shared/x_sample_59.gtf) <(grep -v '^#' many_shared/x_sample_1.gtf) && [ -s many_shared/x_sample_59.gtf ]
ok "CRAM: classes shares the reference across 60 samples with -p 4" $?
for i in swap extra
do
	mkdir $i.bam_out $i.cram_out
	"$WD/classes" -b s1.bam -b $i.bam -s bam/subexon/psiclass_subexon_combined.out -o $i.bam_out/x > $i.log 2>&1 &&
		"$WD/classes" --ref ref_extra.fa -b s1.cram -b $i.cram -s bam/subexon/psiclass_subexon_combined.out -o $i.cram_out/x >> $i.log 2>&1 &&
		grep -q '^chr2' $i.cram_out/x_sample_0.gtf &&
		[ -s $i.cram_out/x_sample_1.gtf ] &&
		cmp -s <(grep -v '^#' $i.bam_out/x_sample_0.gtf) <(grep -v '^#' $i.cram_out/x_sample_0.gtf) &&
		cmp -s <(grep -v '^#' $i.bam_out/x_sample_1.gtf) <(grep -v '^#' $i.cram_out/x_sample_1.gtf)
	ok "CRAM: samples with different chromosome lists ($i)" $?
done

### Errors
for p in 1 2
do
	stops noref$p "s2.cram" -b s1.bam,s2.cram -p $p ; ok "Error: no reference, -p $p" $?
	stops wrong$p "s2.cram" -b s1.bam,s2.cram --ref genome/wrong.fa -p $p ; ok "Error: wrong reference, -p $p" $?
	stops other$p "s2.cram" -b s1.bam,s2.cram --ref genome/other.fa -p $p ; ok "Error: chromosome not in the reference, -p $p" $?
	stops cutcram$p "cut.cram" -b s2.cram,cut.cram --ref genome/ref.fa -p $p ; ok "Error: truncated CRAM, -p $p" $?
	stops cutbam$p "cut.bam" -b s2.bam,cut.bam -p $p ; ok "Error: truncated BAM, -p $p" $?
	stops missing$p "missing.bam" -b s1.bam,missing.bam -p $p ; ok "Error: missing file, -p $p" $?
	stops text$p "text.bam" -b s1.bam,text.bam -p $p ; ok "Error: not an alignment file, -p $p" $?
done
stops first "missing.bam" -b missing.bam ; ok "Error: missing first file" $?
stops badref "no_such.fa" -b s1.cram --ref no_such.fa ; ok "Error: missing reference file" $?
stops noeof "noeof.bam" -b s2.bam,noeof.bam ; ok "Error: BAM truncated at block boundary (missing EOF)" $?
stops fastq "reads.fq" -b reads.fq ; ok "Error: FASTQ rejected as alignment input" $?
stops fasta "seq.fa" -b seq.fa ; ok "Error: FASTA rejected as alignment input" $?
! "$WD/junc" bad.sam -a > /dev/null 2>&1 ; ok "Error: corrupted SAM rejected by junc" $?
! "$WD/subexon-info" s1.bam bam/splice/psiclass_bam_0.splice --ref > /dev/null 2>&1 ; ok "Error: subexon-info rejects missing --ref argument" $?

### Options
sed 's/^\(read[^	]*\)	/\1.1	/' small_s1.sam | "$SAMTOOLS" view --no-PG -b -o suffix.bam -
"$WD/psiclass" -b suffix.bam -o suffix/ > suffix.log 2>&1 && grep -q "classes .*--hasMateIdSuffix" suffix.log
ok "Options: read id suffix found" $?
! grep -q "hasMateIdSuffix" bam.log
ok "Options: no read id suffix found in the example" $?
"$WD/psiclass" -b s1.cram,s2.cram --mateIdx 1 --stranded rf --ref genome/ref.fa -o opts/ > opts.log 2>&1 && [ -s opts/psiclass_vote.gtf ]
ok "Options: --mateIdx 1 with --stranded" $?
cp s1.bam gone1.bam ; cp s2.bam gone2.bam
"$WD/psiclass" -b gone1.bam,gone2.bam -o gone/ > gone.log 2>&1 && rm gone1.bam gone2.bam gone/psiclass_vote.gtf &&
	"$WD/psiclass" -b gone1.bam,gone2.bam -o gone/ --stage 4 > gone.log 2>&1 && same_results bam gone
ok "Options: --stage 4 without the alignment files" $?
cp s1.cram gone1.cram ; cp s2.cram gone2.cram ; cp genome/ref.fa gone_ref.fa
"$WD/psiclass" -b gone1.cram,gone2.cram --ref gone_ref.fa -o gone_cram/ > gone_cram.log 2>&1 &&
	rm -f gone1.cram gone2.cram gone_ref.fa gone_ref.fa.fai gone_cram/psiclass_vote.gtf &&
	"$WD/psiclass" -b gone1.cram,gone2.cram --ref gone_ref.fa -o gone_cram/ --stage 4 > gone_cram.log 2>&1 &&
	same_results bam gone_cram
ok "Options: --stage 4 without CRAM or reference files" $?

echo "$passed passed, $failed failed"
[ "$failed" -eq 0 ]
