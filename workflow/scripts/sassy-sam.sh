# run code
perl - "${snakemake_input[0]}" "${snakemake_input[1]}" ${snakemake_params[opts]} > "${snakemake_output[0]}" 2>> "${snakemake_log[0]}" <<"EOF"
#!/usr/bin/env perl
use warnings;
use strict;

use FindBin;                     # locate this script
use lib "$FindBin::RealBin/lib";  # use the lib directory
use biointbasics;

#===DESCRIPTION=================================================================
# A wrapper for sassy search to produce SAM format printed on STDOUT.

my $description = 
    "Description:\n\t" .
    "A wrapper for sassy search to produce SAM format printed on STDOUT.\n";
my $usage = 
    "Usage:\n\t$0 [OPTIONS] [reference FASTA file] [query FASTA file]\n";
my $options = 
    "Options:\n" .
    "\t-h | --help\n\t\tPrint the help message; ignore other arguments.\n" .
    "\t-k <int>\n\t\tReport matches up to (and including) this distance threshold (default: 3)\n" .
    "\n";
my $info = {
    description => $description,
    usage => $usage,
    options => $options,
};

#===MAIN========================================================================


my $program = "sassy-sam.pl";
my $version = "0.1";
my $cmd = join(" ", $program, @ARGV);

my $k = 3;
my @keep;
my $i = 0;
my $skip;
for (@ARGV) {
    unless ($skip && $skip eq $i) {
        if (/^--?k?$/) {
            $k = $ARGV[$i + 1];
            $skip = $i + 1;
        } else {
            push @keep, $_;
        }
    }
    $i++;
}
@ARGV = @keep;

# Print help if needed
biointbasics::print_help(\@ARGV, $info);

my ($ref_file, $query_file) = @ARGV;
die "ERROR: Incorrect number of arguments or input files not found" unless $ref_file && $query_file && -e $ref_file && -e $query_file && scalar(@ARGV) == 2;

my $mapq = 255;
my $seq = "";
my $qual = "*";

# die "Dev: >$ref_file< and >@ARGV<\n";
print "\@HD\tVN:1.3\tSO:unsorted\n";
my ($ref_len, $ref_ids) = &read_fasta_length($ref_file);
my ($query_len) = &read_fasta_length($query_file);
for (@{$ref_ids}) {
    print "\@SQ\tSN:$_\tLN:" . $ref_len->{$_} . "\n";
}

my $sassy_version = `sassy --version`;
$sassy_version =~ s/^sassy\s*(\S+)\R*/$1/;

my $sassy_cmd = "sassy search -f $ref_file -a iupac -k $k --sam $query_file";
open(my $sassy_in, "$sassy_cmd |") or die "ERROR: Could not run sassy search: $!";

my $pg = "";
$pg = "\@PG\tID:sassy\tPN:sassy\tVN:$sassy_version\tCL:sassy search -f $ref_file -a iupac -k $k --sam $query_file\n";
$pg .= "\@PG\tID:$program\tPN:$program\tVN:$version\tCL:$cmd\n";
print $pg;

while(<$sassy_in>) {
    if (/^pat_id\t/) {
        # skip header line
        next;
    }
    s/\R+//;
    my ($ref_id, $query_text_id, $edit_dist, $ori, $start_pos, $end_pos, $seq, $cigar) = split/\t/;
    my $pos = 1;
    # need to flip insertions and deletions in the CIGAR string to match SAM format
    $cigar =~ tr/ID/DI/;
    if ($cigar =~ s/^(\d+)[SH]//) {
        $pos .= $1;
    }
    my ($query_id) = split/\s+/, $query_text_id;
    my $bitflag = 0;
    
	my $clip2 = $query_len->{$query_id} - $end_pos;
	my $start = "";
    $start = $start_pos . "H" if $start_pos > 0;
	my $end = "";
	$end = $clip2 . "H" if $clip2;
    if ($ori eq "-") {
        $bitflag = 16;
        $seq = &reverse_seq($seq);
        ($start, $end) = ($end, $start);
    }
    $cigar = $start . $cigar . $end;

	# Check for gaps in the alignemnt
    my $gapcount = () = $cigar =~ /[DIN]/g;
    my @matches = $cigar =~ /(\d+)[=XM]/g;
    my @indel = $cigar =~ /(\d+)[DIN]/g;

    my $aln_len = 0;
    for (@matches) {
		$aln_len += $_;
    }
	my $identical = $aln_len - $edit_dist;
    my $score = 5 * $identical - 4 * $edit_dist - 8 * $gapcount;
	print join("\t", $query_id, $bitflag, $ref_id, $pos, $mapq, $cigar, "*", 0, 0, uc($seq), $qual, "NM:i:" . $edit_dist, "AS:i:" . $score) . "\n";
}

close $sassy_in;

# subroutine
sub read_fasta_length {
    my ($file) = @_;
    my %hash;
    my @list;
    # Use STDIN if file is '-'
    $file = undef if $file && $file eq '-';
    my $in;
    if ($file && -e $file) {
	    open $in, '<', $file || die $!;
    } else {
	    $in = *STDIN;
    }
    # Store the sequence id
    my $seqid;
    for (<$in>) {
        # Remove line endings
        s/\R//g;
        # Skip empty lines
        next if /^\s*$/;
        # Check wheter it is an id line
        if (/^>(\S+)/) {
            $seqid = $1;
            push @list, $seqid;
        } else {
            s/\s+//g;
            # Add to the sequence
            $hash{$seqid} += length($_);
        }
    }
    close $in;
    return \%hash, \@list;
}

sub read_fasta {
    my ($file) = @_;
    my %hash;
    my @list;
    # Use STDIN if file is '-'
    $file = undef if $file && $file eq '-';
    my $in;
    if ($file && -e $file) {
	    open $in, '<', $file || die $!;
    } else {
	    $in = *STDIN;
    }
    # Store the sequence id
    my $seqid;
    for (<$in>) {
        # Remove line endings
        s/\R//g;
        # Skip empty lines
        next if /^\s*$/;
        # Check wheter it is an id line
        if (/^>(\S+)/) {
            $seqid = $1;
            push @list, $seqid;
        } else {
            s/\s+//g;
            # Add to the sequence
            $hash{$seqid} .= $_;
        }
    }
    close $in;
    return \%hash, \@list;
}

sub reverse_seq {
    # Reverse complements the sequences
    my ($seq) = @_;
    # Reverse the sequnce
    my $complement = reverse $seq;
    # Complement the sequence
    $complement =~ tr/ACGTacgtWwMmRrSsKkYyBbVvDdHh/TGCAtgcaWwKkYySsMmRrVvBbHhDd/;
    return $complement;
}
EOF
