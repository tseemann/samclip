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
