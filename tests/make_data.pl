#!/usr/bin/env perl

# Make small test data out of the example alignments: keep an empty chr1 and chr2, shortened to
# $length bases, and build a reference that agrees with the reads.
# Usage: perl make_data.pl out_dir s1.sam s2.sam (SAM without header)

use strict ;
use warnings ;

my $length = 300000 ;
my $outdir = shift @ARGV ;

# Random bases between the reads. This generator gives the same sequence on every machine.
my $seed = 1 ;
my @ref ;
for ( my $i = 0 ; $i < $length ; ++$i )
{
	$seed = ( $seed * 1103515245 + 12345 ) % 2147483648 ;
	push @ref, substr( "ACGT", ( $seed >> 16 ) % 4, 1 ) ;
}

foreach my $sam ( @ARGV )
{
	my ( $name ) = ( $sam =~ /([^\/]+)$/ ) ;
	open my $in, "<", $sam or die "$sam: $!\n" ;
	open my $out, ">", "$outdir/small_$name" or die "$outdir/small_$name: $!\n" ;
	print $out "\@HD\tVN:1.0\tSO:coordinate\n\@SQ\tSN:chr1\tLN:60\n\@SQ\tSN:chr2\tLN:$length\n" ;
	while ( <$in> )
	{
		my @cols = split /\t/ ;
		next if ( $cols[2] ne "chr2" ) ;
		print $out $_ ;

		my $pos = $cols[3] - 1 ;
		my $readPos = 0 ;
		while ( $cols[5] =~ /(\d+)([MIDNSHP=X])/g )
		{
			my ( $len, $op ) = ( $1, $2 ) ;
			if ( $op =~ /[M=X]/ )
			{
				@ref[$pos .. $pos + $len - 1] = split //, substr( $cols[9], $readPos, $len ) ;
			}
			$pos += $len if ( $op =~ /[MDN=X]/ ) ;
			$readPos += $len if ( $op =~ /[MIS=X]/ ) ;
		}
	}
	close $in ;
	close $out ;
}

open my $fa, ">", "$outdir/ref.fa" or die "$outdir/ref.fa: $!\n" ;
print $fa ">chr1\n", "ACGT" x 15, "\n>chr2\n" ;
for ( my $i = 0 ; $i < $length ; $i += 60 )
{
	my $end = $i + 59 < $length ? $i + 59 : $length - 1 ;
	print $fa join( "", @ref[$i .. $end] ), "\n" ;
}
close $fa ;
