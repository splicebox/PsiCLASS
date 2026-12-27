#!/usr/bin/env bash

# Check that PsiCLASS gives the same results for BAM and CRAM input.
# Needs samtools 1.10 or newer to make the CRAM files. Run "make" first.
# Usage: tests/run_tests.sh [PsiCLASS directory (default: the one containing this script)]

unset CDPATH
TESTS=$(cd "$(dirname "$0")" && pwd)
WD=$(cd "${1:-$TESTS/..}" && pwd)
SAMTOOLS=${SAMTOOLS:-samtools}
case $SAMTOOLS in /*) ;; */*) SAMTOOLS=$PWD/$SAMTOOLS ;; esac
"$SAMTOOLS" --version > /dev/null || { echo "The tests need samtools 1.10 or newer. Set SAMTOOLS to its path." ; exit 1 ; }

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

# Make the CRAM files in version 3.0, which every htslib that PsiCLASS accepts can read.
to_cram() { "$SAMTOOLS" view --no-PG -C --output-fmt-option version=3.0 "$@" ; }

for i in 1 2 ; do "$SAMTOOLS" view "$WD/example/s$i.bam" > s$i.sam || exit 1 ; done
perl "$TESTS/make_data.pl" . s1.sam s2.sam || exit 1
for i in 1 2
do
	"$SAMTOOLS" view --no-PG -b -o s$i.bam small_s$i.sam || exit 1
	to_cram -T ref.fa -o s$i.cram small_s$i.sam || exit 1
	to_cram -T ref.fa --output-fmt-option embed_ref=1 -o embed$i.cram small_s$i.sam || exit 1
done
"$SAMTOOLS" view --no-PG -C -T ref.fa -o default.cram small_s1.sam || exit 1
# STAR gives the mismatches in nM. It adds NM only if asked to, but htslib computes NM for CRAM anyway.
# Every 20th base of this reference is wrong, so that the reads have a high NM.
awk '/^>/ { print ; next } { for (i = 1 ; i <= length($0) ; i += 20) $0 = substr($0, 1, i - 1) (substr($0, i, 1) == "A" ? "C" : "A") substr($0, i + 1) ; print }' ref.fa > star.fa
for i in 1 2
do
	attributes="" ; if [ $i -eq 2 ] ; then attributes="--outSAMattributes Standard NM " ; fi # STAR ignores this NM.
	awk -v a="$attributes" 'BEGIN { FS = OFS = "\t" } /^@/ { print ; next } !n++ { print "@PG", "ID:STAR", "CL:STAR --runThreadN 1 " a "--outSAMtype BAM" }
		{ gsub(/\t(NM|MD):[^\t]*/, "") ; print $0, "nM:i:3" }' small_s$i.sam > star$i.sam
	"$SAMTOOLS" view --no-PG -b -o star$i.bam star$i.sam || exit 1
	to_cram -T star.fa -o star$i.cram star$i.sam || exit 1
	# The same with NM in the BAM file too, either from STAR or added later.
	"$SAMTOOLS" view --no-PG -h -T star.fa star$i.cram > computed.sam || exit 1
	sed '/^@PG/s/CL:.*/CL:STAR --outSAMattributes NH   HI   nM   NM   --outSAMtype BAM/' computed.sam > starNM$i.sam
	awk '{ print } /^@PG/ { print "@PG\tID:samtools\tPP:STAR\tCL:samtools calmd -b star.bam star.fa" }' computed.sam > calmd$i.sam
	for j in starNM calmd
	do
		"$SAMTOOLS" view --no-PG -b -o $j$i.bam $j$i.sam || exit 1
		to_cram -T star.fa -o $j$i.cram $j$i.sam || exit 1
	done
	# Aligners may leave out the sequence of secondary alignments.
	awk 'BEGIN { FS = OFS = "\t" } !/^@/ && ++n % 3 == 0 { $10 = $11 = "*" } { print }' small_s$i.sam > noseq$i.sam
	"$SAMTOOLS" view --no-PG -b -o noseq$i.bam noseq$i.sam || exit 1
	to_cram -T ref.fa -o noseq$i.cram noseq$i.sam || exit 1
done
mkdir genome
mv ref.fa genome/ref.fa # The CRAM headers now point to a file that does not exist.
rm -f ref.fa.fai
sed 's/A/C/g' genome/ref.fa > genome/wrong.fa
printf '>chrX\nACGT\n' > genome/other.fa
size=$(wc -c < s1.cram) ; head -c $((size / 2)) s1.cram > cut.cram
size=$(wc -c < s1.bam) ; head -c $((size / 2)) s1.bam > cut.bam
perl -e 'local $/; open my $f,"<","s1.bam" or die; binmode $f; my $d=<$f>; open my $o,">","noeof.bam" or die; binmode $o; print $o substr($d,0,length($d)-28);'
perl -e 'local $/; open my $f,"<","s1.bam" or die; binmode $f; my $d=<$f>; substr($d,length($d)/2,64)="\0"x64; open my $o,">","damaged.bam" or die; binmode $o; print $o $d;'
cp s1.cram cram_named.bam
echo "not an alignment file" > text.bam
printf '@r1\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII\n' > reads.fq
printf '>chr1\nACGTACGTACGTACGTACGTACGT\n' > seq.fa
printf '@HD\tVN:1.0\tSO:coordinate\n@SQ\tSN:chr2\tLN:300000\nread1\t0\tchr2\t100\t60\t25M100N25M\t*\t0\t0\t' > bad.sam
# htslib 1.10 crashes if a SAM file with a header is compressed with gzip instead of bgzip.
if command -v bgzip > /dev/null 2>&1 ; then bgzip -c small_s1.sam > s1.sam.gz ; else gzip -c small_s1.sam > s1.sam.gz ; fi
# Only the spliced reads, so that losing the first one changes the junctions.
awk '!/^@/ && $6 ~ /N/' small_s1.sam > nohdr_s1.sam
gzip -c nohdr_s1.sam > nohdr_s1.sam.gz
# The second sample again, with its chromosomes in another order or with one more chromosome.
{ cat genome/ref.fa ; echo ">extra" ; sed -n 2p genome/ref.fa ; } > ref_extra.fa
awk '/^@SQ/ && !chr1 { chr1 = $0 ; next } { print } /^@SQ/ && chr1 { print chr1 }' small_s2.sam > swap.sam
awk '/^@SQ/ && !n++ { print "@SQ\tSN:extra\tLN:60" } { print }' small_s2.sam > extra.sam
for i in swap extra
do
	"$SAMTOOLS" view --no-PG -b -o $i.bam $i.sam || exit 1
	to_cram -T ref_extra.fa -o $i.cram $i.sam || exit 1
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
"$WD/psiclass" -b s1.bam,s2.bam --ref ro_genome/ref.fa -o bam_roref/ > bam_roref.log 2>&1 && same_results bam bam_roref &&
	[ ! -e ro_genome/ref.fa.fai ]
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
"$WD/junc" default.cram -a --ref genome/ref.fa > default.out 2> default.log
cmp -s <("$WD/junc" s1.bam -a) default.out || grep -q "^Error: default.cram .*htslib" default.log
ok "CRAM: the default version of samtools, or a clear error if htslib is too old for it" $?
for i in star starNM calmd noseq
do
	ref=star.fa ; if [ $i = noseq ] ; then ref=genome/ref.fa ; fi
	"$WD/psiclass" -b ${i}1.bam,${i}2.bam -o ${i}_bam/ > $i.log 2>&1 &&
		"$WD/psiclass" -b ${i}1.cram,${i}2.cram --ref $ref -o ${i}_cram/ >> $i.log 2>&1 && same_results ${i}_bam ${i}_cram
	ok "CRAM: same results as BAM ($i)" $?
done
# Only junc uses the bases. Loading them needs the reference, which takes much memory with many samples.
"$WD/subexon-info" s1.cram bam/splice/psiclass_bam_0.splice --ref genome/wrong.fa > nobases.out 2> nobases.log &&
	cmp -s <(grep -v '^#' nobases.out) <(grep -v '^#' bam/subexon/psiclass_subexon_0.out)
ok "CRAM: subexon-info does not load the bases" $?
# The same if a slice may hold several chromosomes. This genome ends too early to be loaded.
to_cram --output-fmt-option multi_seq_per_slice=1 -T genome/ref.fa -o multi.cram small_s1.sam || exit 1
mkdir cut ; cp genome/ref.fa cut/ref.fa ; "$SAMTOOLS" faidx cut/ref.fa || exit 1
head -c 200 genome/ref.fa > cut/ref.fa
"$WD/subexon-info" multi.cram bam/splice/psiclass_bam_0.splice --ref cut/ref.fa > multi.out 2> multi.log &&
	cmp -s <(grep -v '^#' bam/subexon/psiclass_subexon_0.out) <(grep -v '^#' multi.out)
ok "CRAM: subexon-info does not load the bases (several chromosomes per slice)" $?
mkdir nobases
"$WD/classes" -b s1.cram -b s2.cram --ref genome/wrong.fa -s bam/subexon/psiclass_subexon_combined.out -o nobases/x > nobases.log 2>&1 &&
	cmp -s <(grep -v '^#' bam/psiclass_sample_0.gtf) <(grep -v '^#' nobases/x_sample_0.gtf)
ok "CRAM: classes does not load the bases" $?

list=""
for ((i = 0 ; i < 60 ; ++i)) ; do list="$list -b s$((i % 2 + 1)).cram" ; done
mkdir many
(ulimit -S -n 64 ; "$WD/classes" -p 4 --ref genome/ref.fa $list -s bam/subexon/psiclass_subexon_combined.out -o many/x) > many.log 2>&1 &&
	cmp -s <(grep -v '^#' many/x_sample_59.gtf) <(grep -v '^#' many/x_sample_1.gtf) && [ -s many/x_sample_59.gtf ]
ok "CRAM: more samples than the limit on open files" $?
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
	stops noref$p "s2.cram" -b s1.bam,s2.cram -p $p && ! grep -q "trust-splice" noref$p.log ; ok "Error: no reference, -p $p" $?
	stops wrong$p "s2.cram" -b s1.bam,s2.cram --ref genome/wrong.fa -p $p ; ok "Error: wrong reference, -p $p" $?
	stops other$p "s2.cram" -b s1.bam,s2.cram --ref genome/other.fa -p $p ; ok "Error: chromosome not in the reference, -p $p" $?
	stops cutcram$p "cut.cram" -b s2.cram,cut.cram --ref genome/ref.fa -p $p ; ok "Error: truncated CRAM, -p $p" $?
	stops cutbam$p "cut.bam" -b s2.bam,cut.bam -p $p ; ok "Error: truncated BAM, -p $p" $?
	stops missing$p "missing.bam" -b s1.bam,missing.bam -p $p ; ok "Error: missing file, -p $p" $?
	stops text$p "text.bam" -b s1.bam,text.bam -p $p ; ok "Error: not an alignment file, -p $p" $?
done
# This file is only found to be damaged while reading. Without --stage, junc would stop before the other programs.
for i in 0 1 3
do
	cp -R bam stage$i ; rm stage$i/psiclass_vote.gtf
	stops stage$i "damaged.bam" -b s1.bam,damaged.bam --stage $i ; ok "Error: damaged BAM, --stage $i" $?
done
stops emptyref "[-]-ref" -b s1.bam --ref "" ; ok "Error: empty --ref" $?
stops lastref "[-]-ref" -b s1.bam --ref ; ok "Error: --ref without a value" $?
"$WD/classes" -b s1.bam -s bam/subexon/psiclass_subexon_combined.out -o no_such_dir/x > nodir.log 2>&1
[ $? -eq 1 ] && grep -q "^Error.*no_such_dir/x_sample_0.gtf" nodir.log ; ok "Error: classes can not write its output" $?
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
