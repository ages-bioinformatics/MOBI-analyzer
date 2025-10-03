process CHOPPER {
cpus params.chopper_threads
conda "${projectDir}/envs/nanopore.yml"
tag "1/6id$process_id"

input:
	tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads)
output:
	tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file("filtered_reads.fastq.gz"), file("versions.json"), file("chopper.log")
script:
	min_length = params.get(subworkflow).get("min_length", 50)
	max_length = params.get(subworkflow).get("max_length", 500)
	args = params.get(subworkflow).get("chopper_args", "-q 10")
	"""
	chopper_version=\$(chopper --version | cut -f 2 -d" ")

	bio_tool_version_manager add -n mb-ampseq --wf_version ${workflow.manifest.version} -t chopper --tool_version "\$chopper_version" -p="-q 8 --minlength ${min_length} --maxlength ${max_length}" -f versions.json

	less $reads | chopper $args --minlength ${min_length} --maxlength ${max_length} --threads ${task.cpus} 2> unprocessed.log | gzip -c > filtered_reads.fastq.gz
	grep -o "[0-9]*" unprocessed.log | sort -rh | sed '1s~^~chopper: Total reads\\;~;2s~^~chopper: filtered\\;~;' > chopper.log
	"""
}

process AMPLICON_SORT {
cpus params.amplicon_sort_threads
conda "${projectDir}/envs/nanopore.yml"
tag "3/6id$process_id"

input:
        tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads), file("prev_versions.json"), file(prev_log)
output:
        tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file("*/*_consensussequences*.fasta"), file("versions.json"), file("amplicon_sort.log")
script:
	min_length = params.get(subworkflow).get("min_length", 50)
	max_reads = params.get(subworkflow).get("amplicon_sorter_max_reads", 400000)
        """
	pushd ${projectDir}
	sorter_version=\$(python -c 'from bin.amplicon_sorter import version;print(version)')
	popd

	rfname=\$(echo $reads | sed 's~.gz\$~~')
	zcat $reads > "\$rfname"

	amplicon_sorter.py -i "\$rfname" -o . -np ${task.cpus} -min ${min_length} --maxreads $max_reads --allreads
	mv */results.txt amplicon_sort.log

        bio_tool_version_manager add -t amplicon_sorter --tool_version "\${sorter_version}" -p="-min ${min_length} --maxreads 400000 --allreads" -f versions.json
	
        """
}
