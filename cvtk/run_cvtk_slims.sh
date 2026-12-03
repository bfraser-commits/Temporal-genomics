#!/bin/bash

# Loop from run1 to run100
for i in {1..500}; do
  # Construct the run number
  run="run${i}"

  # Construct the paths
  vcf="../vcftools/slims/final_merged_iterations_mult_pops_nomiss/${run}_merged_all_populations.recode.vcf"
  popmap="../vcftools/slims/popmaps_final_merge_mult_pops/${run}_merged_all_populations.recode.popmap"
  output="slims_out_mult_pops/${run}_out.tsv"

  # Run the Python script with the constructed paths
  python FIBR_slim_test.py --vcf "$vcf" --popmap "$popmap" --output "$output"
done
