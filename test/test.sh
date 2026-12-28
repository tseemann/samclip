#!/usr/bin/env bats

setup() {
  name="samclip"
  bats_require_minimum_version 1.5.0
  dir=$(dirname "$BATS_TEST_FILENAME")
  cd "$dir"
  bin="$dir/../$name"
  exe="$bin --ref test.fna"
}

@test "Script syntax check" {
  run -0 perl -c "$bin"
}
@test "Version" {
  run -0 $bin -v
  [[ "${lines[0]}" =~ "$name" ]]
}
@test "Help" {
  run -0 $bin -h
  [[ "$output" =~ "USAGE" ]]
}
@test "No parameters" {
  run ! $bin
}
@test "Bad option" {
  run ! $bin -Y
  [[ "$output" =~ "Unknown option" ]]
  [[ ! "$output" =~ "USAGE" ]]
}
@test "Passing a folder" {
  run ! $bin $dir
  [[ "$output" =~ "ERROR" ]]
}
@test "Empty input" {
  run ! $bin /dev/null
  [[ "$output" =~ "ERROR" ]]
}

@test "Non-existent --ref" {
  run ! $bin --ref does_not_exist.fasta
  [[ "$output" =~ "ERROR" ]]
}
@test "Empty --ref index" {
  run ! $bin --ref empty.fai test.sam
  [[ "$output" =~ "ERROR" ]]
}
@test "Empty SAM file" {
  run -0 $bin --ref empty.fai /dev/null
  [[ "$output" =~ "Found 0 seq" ]]
}
@test "Empty SAM but good --ref" {
  run -0 $exe /dev/null
  [[ "$output" =~ "Found 4 seq" ]]
}
@test "Accept STDIN" {
  run -0 $exe < test.sam
  [[ "$output" =~ "SN:contig04" ]]
  [[ "$output" =~ "Header contained 5 lines" ]]
}
@test "Accept ARGV" {
  run -0 $exe test.sam
  [[ "$output" =~ "SN:contig04" ]]
  [[ "$output" =~ "Header contained 5 lines" ]]
}
@test "Parameter --max" {
  run -0 $exe --max 0 test.sam
  [[ "$output" =~ "SN:contig04" ]]
  [[ "$output" =~ "Header contained 5 lines" ]]
}
@test "Parameter --invert" {
  run -0 $exe --invert --max 0 test.sam
  [[ "$output" =~ "SN:contig04" ]]
  [[ "$output" =~ "SAM records 249" ]]
  # test.sam has 0 rejected records, so --invert must output 0 alignment lines
  local rejected=$( $exe --invert --max 0 test.sam 2>/dev/null | grep -cv '^@' || true )
  [[ $rejected -eq 0 ]]
  # a mid-contig clipped read should be rejected normally and emitted with --invert
  local sam=$'@SQ\tSN:contig01\tLN:560\nr1\t0\tcontig01\t100\t60\t20S30M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t*\n'
  local normal_out=$( printf '%s' "$sam" | $exe --max 5 2>/dev/null | grep -cv '^@' || true )
  local invert_out=$( printf '%s' "$sam" | $exe --invert --max 5 2>/dev/null | grep -cv '^@' || true )
  [[ $normal_out -eq 0 ]]
  [[ $invert_out -eq 1 ]]
}
@test "Contig end uses aligned reference length" {
  # contig01 len=560; POS=1 CIGAR=40S30M30S ends at ref pos 30, not at contig end
  local sam=$'@SQ\tSN:contig01\tLN:560\nr1\t0\tcontig01\t1\t60\t40S30M30S\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA\t*\n'
  local kept=$( printf '%s' "$sam" | $exe --max 5 2>/dev/null | grep -cv '^@' || true )
  [[ $kept -eq 0 ]]
}
@test "Parameter --progress" {
  run -0 $exe --progress 50 test.sam
  [[ "$output" =~ "SN:contig03" ]]
  [[ "$output" =~ "Processed 200 records" ]]
}
@test "Parameter --progress 0 disables progress" {
  run -0 $exe --progress 0 test.sam
  [[ ! "$output" =~ "Processed" ]]
}
@test "Negative --max" {
  run ! $exe --max -1 /dev/null
  [[ "$output" =~ "ERROR" ]]
}
@test "Direct .fai path in --ref" {
  run -0 $bin --ref test.fna.fai test.sam
  [[ "$output" =~ "Found 4 seq" ]]
  [[ "$output" =~ "SAM records 249" ]]
}
@test "Multiple SAM input files" {
  run -0 $exe test.sam test.sam
  [[ "$output" =~ "SAM records 498" ]]
}

make_sam() {
  local pos=$1 cigar=$2 seq=${3:-*}
  printf '@SQ\tSN:contig01\tLN:560\nr1\t0\tcontig01\t%s\t60\t%s\t*\t0\t0\t%s\t*\n' "$pos" "$cigar" "$seq"
}

count_kept() {
  $exe "$@" 2>/dev/null | grep -cv '^@' || true
}

@test "Parameter --max exact boundary" {
  [[ $(make_sam 100 5S50M | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 6S50M | count_kept --max 5) -eq 0 ]]
  [[ $(make_sam 100 50M5S | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 50M6S | count_kept --max 5) -eq 0 ]]
}
@test "Hard and combined H+S clips" {
  [[ $(make_sam 100 5H50M   | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 6H50M   | count_kept --max 5) -eq 0 ]]
  [[ $(make_sam 100 2H3S50M | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 3H3S50M | count_kept --max 5) -eq 0 ]]
  [[ $(make_sam 100 50M2S3H | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 50M3S3H | count_kept --max 5) -eq 0 ]]
}
@test "Contig start and end boundaries" {
  # left edge: start <= 1 + L (11 <= 11 kept; 12 > 11 dropped)
  [[ $(make_sam 11 10S50M | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 12 10S50M | count_kept --max 5) -eq 0 ]]
  # right edge on contig01 (len=560): end >= 560 - R (550 >= 550 kept; 549 < 550 dropped)
  [[ $(make_sam 501 50M10S | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 500 50M10S | count_kept --max 5) -eq 0 ]]
}
@test "Contig end with indels and SEQ=*" {
  # ref-consuming ops in 20M5D20M10I10=5X10S = 20+5+20+10+5 = 60bp
  # POS=496 -> end=555 >= 560-10 (kept); POS=480 -> end=539 < 550 (dropped)
  [[ $(make_sam 496 20M5D20M10I10=5X10S '*' | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 480 20M5D20M10I10=5X10S '*' | count_kept --max 5) -eq 0 ]]
}
@test "Unmapped reads pass through" {
  local unmapped=$'@SQ\tSN:contig01\tLN:560\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n'
  [[ $(printf '%s' "$unmapped" | count_kept --max 0) -eq 1 ]]
  [[ $(printf '%s' "$unmapped" | count_kept --invert --max 0) -eq 0 ]]
}
@test "Parameter --debug" {
  run -0 bash -c "printf '@SQ\tSN:contig01\tLN:560\nr1\t0\tcontig01\t100\t60\t20S30M\t*\t0\t0\t*\t*\n' | $exe --debug --max 5"
  [[ "$output" =~ "BAD!" ]]
  run -0 bash -c "printf '@SQ\tSN:contig01\tLN:560\nr1\t0\tcontig01\t100\t60\t3S30M\t*\t0\t0\t*\t*\n' | $exe --debug --max 5"
  [[ "$output" =~ "GOOD" ]]
}
@test "Parameter --total" {
  # 3S50M3S: L=3 R=3 -> kept per-end with --max 5, rejected with --total (L+R=6)
  [[ $(make_sam 100 3S50M3S | count_kept --max 5) -eq 1 ]]
  [[ $(make_sam 100 3S50M3S | count_kept --max 5 --total) -eq 0 ]]
  # 2S50M3S: L+R=5 <= 5 -> kept with --total
  [[ $(make_sam 100 2S50M3S | count_kept --max 5 --total) -eq 1 ]]
  # issue #12 example: 229S39M183S at POS=300 (mid-contig) with --max 250 -> kept per-end, rejected with --total (412 > 250)
  [[ $(make_sam 300 229S39M183S | count_kept --max 250) -eq 1 ]]
  [[ $(make_sam 300 229S39M183S | count_kept --max 250 --total) -eq 0 ]]
  # contig edge still zeroes overhanging end before summing
  [[ $(make_sam 1 10S50M4S | count_kept --max 5 --total) -eq 1 ]]
  [[ $(make_sam 1 10S50M6S | count_kept --max 5 --total) -eq 0 ]]
}
