# get the 3'end as polyA site
rule get_polyA_site_raw:
	input:"07_merged/merged.sort.bed"
	output:"08_merge_pA/raw.pas.bed"
	script:"../scripts/get_polyA_site_raw.py"

# recode, create APA index file
# merge APA sites within 24nt, get feature row name.
# if cluster longer than 24nt, then keep 12nt before and after, others recluster.
rule merge_pA:
	input: "08_merge_pA/raw.pas.bed"
	output: "08_merge_pA/pasPostions_siteAndIncludes_PY.json", "08_merge_pA/pasPostions_siteAndIncludes_PY.bed"
	log: "08_merge_pA/pasPostions_siteAndIncludes_PY.json.log"
	script: "../scripts/a05_merge_pA_by_distance.py"