use strict;
use warnings;
use IO::Uncompress::Gunzip qw($GunzipError);
use IO::Compress::Gzip qw($GzipError);

my ($matrix, $ranges_path, $output_dir, $counts_path) = @ARGV;
open my $range_handle, '<', $ranges_path or die $!;
my $header = <$range_handle>;
my @ranges;
while (my $line = <$range_handle>) {
  chomp $line;
  my @fields = split /\t/, $line, -1;
  push @ranges, {
    range_index => $fields[0],
    section_file => $fields[2],
    start => $fields[3],
    finish => $fields[4],
    columns => $fields[5],
    keep => $fields[6]
  };
}
close $range_handle;
my $input = $matrix eq '-' ? \*STDIN : IO::Uncompress::Gunzip->new($matrix);
die $GunzipError if !defined $input;
<$input>;
<$input>;
my $current = 0;
my $output;
my @nonzero = (0) x scalar @ranges;
while (my $line = <$input>) {
  my ($row, $column, $value) = split /\s+/, $line;
  while ($current < @ranges && $column > $ranges[$current]{finish}) {
    if (defined $output) {
      $output->close or die $GzipError;
      undef $output;
    }
    $current++;
  }
  next if $current >= @ranges || $column < $ranges[$current]{start};
  if ($ranges[$current]{keep}) {
    if (!defined $output) {
      my $path = "$output_dir/$ranges[$current]{section_file}.body.gz";
      $output = IO::Compress::Gzip->new($path) or die $GzipError;
    }
    my $local_column = $column - $ranges[$current]{start} + 1;
    print {$output} "$row $local_column $value\n";
    $nonzero[$current]++;
  }
}
if ($matrix ne '-') {
  $input->close or die $GunzipError;
}
if (defined $output) {
  $output->close or die $GzipError;
}
open my $count_handle, '>', $counts_path or die $!;
print {$count_handle} "range_index\tsection_file\tcolumns\tnonzero\n";
for my $index (0 .. $#ranges) {
  if ($ranges[$index]{keep}) {
    print {$count_handle} join("\t", $ranges[$index]{range_index}, $ranges[$index]{section_file}, $ranges[$index]{columns}, $nonzero[$index]), "\n";
  }
}
close $count_handle;
