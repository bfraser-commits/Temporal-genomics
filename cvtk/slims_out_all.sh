#!/bin/bash

# Check if a directory is provided as an argument
if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <input_directory>"
  exit 1
fi

# Get the input directory from the command line argument
input_dir="$1"

# Check if the directory exists
if [[ ! -d "$input_dir" ]]; then
  echo "Error: Directory '$input_dir' does not exist."
  exit 1
fi

# Output files for the results
ca_time_file="CA_time.txt"
ta_time_file="TA_time.txt"
ll_time_file="LL_time.txt"
ul_time_file="UL_time.txt"

#first time period between pops
ca_ta_1_file="CA_TA_1.txt"
ca_ll_1_file="CA_LL_1.txt"
ca_ul_1_file="CA_UL_1.txt"
ta_ll_1_file="TA_LL_1.txt"
ta_ul_1_file="TA_UL_1.txt"
ll_ul_1_file="LL_UL_1.txt"

#second time period between pops
ca_ta_2_file="CA_TA_2.txt"
ca_ll_2_file="CA_LL_2.txt"
ca_ul_2_file="CA_UL_2.txt"
ta_ll_2_file="TA_LL_2.txt"
ta_ul_2_file="TA_UL_2.txt"
ll_ul_2_file="LL_UL_2.txt"

# Clear old output files
> "$ca_time_file"
> "$ta_time_file"
> "$ll_time_file"
> "$ul_time_file"
> "$ca_ta_1_file"
> "$ca_ll_1_file"
> "$ca_ul_1_file"
> "$ta_ll_1_file"
> "$ta_ul_1_file"
> "$ll_ul_1_file"
> "$ca_ta_2_file"
> "$ca_ll_2_file"
> "$ca_ul_2_file"
> "$ta_ll_2_file"
> "$ta_ul_2_file"
> "$ll_ul_2_file"

# Loop through all .out files in the specified directory
for file in "$input_dir"/*.tsv; do
  # Check if the file exists to avoid wildcard issues with no matches
  if [[ -f $file ]]; then
    # Extract the value at [3,1] (3rd row, 1st column), assuming tab-delimited
    ca_result=$(awk -F'\t' 'NR==3 {print $1}' "$file")
    # Extract the value at [5,3] 
    ta_result=$(awk -F'\t' 'NR==5 {print $3}' "$file")
	#Extract the value at  [5,7]
	ll_result=$(awk -F'\t' 'NR==7 {print $5}' "$file")
	ul_result=$(awk -F'\t' 'NR==9 {print $7}' "$file")
	
	#now time 1
	ca_ta_1_result=$(awk -F'\t' 'NR==4 {print $1}' "$file")
	ca_ll_1_result=$(awk -F'\t' 'NR==6 {print $1}' "$file")
	ca_ul_1_result=$(awk -F'\t' 'NR==8 {print $1}' "$file")
	ta_ll_1_result=$(awk -F'\t' 'NR==6 {print $3}' "$file")
	ta_ul_1_result=$(awk -F'\t' 'NR==8 {print $3}' "$file")
	ll_ul_1_result=$(awk -F'\t' 'NR==8 {print $5}' "$file")

	#now time 2
	ca_ta_2_result=$(awk -F'\t' 'NR==5 {print $2}' "$file")
	ca_ll_2_result=$(awk -F'\t' 'NR==7 {print $2}' "$file")
	ca_ul_2_result=$(awk -F'\t' 'NR==9 {print $2}' "$file")
	ta_ll_2_result=$(awk -F'\t' 'NR==7 {print $4}' "$file")
	ta_ul_2_result=$(awk -F'\t' 'NR==9 {print $4}' "$file")
	ll_ul_2_result=$(awk -F'\t' 'NR==9 {print $6}' "$file")
	

    # Append results to the respective output files
    echo "$file: $ca_result" >> "$ca_time_file"
    echo "$file: $ta_result" >> "$ta_time_file"
	echo "$file: $ll_result" >> "$ll_time_file"
	echo "$file: $ul_result" >> "$ul_time_file"
	echo "$file: $ca_ta_1_result" >> "$ca_ta_1_file"
	echo "$file: $ca_ll_1_result" >> "$ca_ll_1_file"
	echo "$file: $ca_ul_1_result" >> "$ca_ul_1_file"
	echo "$file: $ta_ll_1_result" >> "$ta_ll_1_file"
	echo "$file: $ta_ul_1_result" >> "$ta_ul_1_file"
	echo "$file: $ll_ul_1_result" >> "$ll_ul_1_file"
	echo "$file: $ca_ta_2_result" >> "$ca_ta_2_file"
	echo "$file: $ca_ll_2_result" >> "$ca_ll_2_file"
	echo "$file: $ca_ul_2_result" >> "$ca_ul_2_file"
	echo "$file: $ta_ll_2_result" >> "$ta_ll_2_file"
	echo "$file: $ta_ul_2_result" >> "$ta_ul_2_file"
	echo "$file: $ll_ul_2_result" >> "$ll_ul_2_file"
	
  fi
done

# Print the results
echo "Results written to $ca_time_file and $ta_time_file" and "$ll_time_file" and "$ul_time_file" and "$ca_ta_1_file" and "$ca_ll_1_file" and "$ca_ul_1_file" and "$ta_ll_1_file" and "$ta_ul_1_file" and "$ll_ul_1_file" and "$ca_ta_2_file" and "$ca_ll_2_file" and "$ca_ul_2_file" and "$ta_ll_2_file" and "$ta_ul_2_file" and "$ll_ul_2_file"