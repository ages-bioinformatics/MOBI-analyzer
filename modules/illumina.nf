process CUTADAPT {
conda "${projectDir}/envs/default.yml"
tag "2/6id$process_id"

input:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads), file("prev_versions.json"), val(technology)

output:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file("*_cutadapt.fastq.gz"), file("versions.json"), file("cutadapt.log")

script:
if ( technology.toLowerCase() == "nanopore") {
	args = params.get(subworkflow).get("cutadapt_longread_args", "")
} else {
	args = params.get(subworkflow).get("cutadapt_args")
}
paired_ends = (reads.size() == 2)
"""

cutadapt_version=\$(cutadapt --version)

if [ \$(wc -l "prev_versions.json" | cut -f 1 -d" ") -gt 1 ]; then
	cp "prev_versions.json" versions.json
fi

python_version=\$(python --version | grep -o "[0-9.]*")
bio_tool_version_manager add -n mb-ampseq --wf_version ${workflow.manifest.version} -t python --tool_version \$python_version -f versions.json
bio_tool_version_manager add -t cutadapt --tool_version \$cutadapt_version -p='$args' -f versions.json

if [ $paired_ends == "true" ]; then
	cutadapt $args -o R1_cutadapt.fastq.gz -p R2_cutadapt.fastq.gz $reads > cutadapt.log
elif [ $technology == "nanopore" ]; then
	cutadapt $args -o R1_cutadapt.fastq.gz $reads > cutadapt.log
else
	# filter out all params for read2 (-A and -G), add -n 2 flag to allow trimming on both ends of sequence
	single_end_args=\$(echo $args | tr "-" "\\n" | grep -v "^[AG]" | tr "\\n" "-" | sed 's~-\$~ -n 2~')
	cutadapt \$single_end_args  -o R1_cutadapt.fastq.gz $reads > cutadapt.log
fi
"""
}

process TRIMMOMATIC {
conda "${projectDir}/envs/default.yml"
tag "3/6id$process_id"

input:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads), file("versions_prev.json"), file("dummy.log")

output:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file("trimmomatic*.fastq"), file("versions.json"), file("trimmomatic.log")

script:
args = params.get(subworkflow).get("trimmomatic_args")
paired_ends = (reads.size() == 2)

"""
trimmomatic_version=\$(trimmomatic -version)
cp versions_prev.json versions.json
bio_tool_version_manager add -t trimmomatic --tool_version \$trimmomatic_version -p '$args' -f versions.json

if [ $paired_ends == "true" ]; then
	trimmomatic PE $reads -baseout trimmomatic.fastq $args 2> trimmomatic.log
	rm -f trimmomatic_{1,2}U.fastq
else
	trimmomatic SE $reads trimmomatic.fastq $args 2> trimmomatic.log
fi
"""
}

process FASTQ_JOIN {
tag "4/6id$process_id"
conda "${projectDir}/envs/default.yml"
//scratch true

input:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads), file("versions_prev.json"), file("dummy.log")

output:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file("FastQtoFasta_*.fasta"), file("versions.json"), file("fastq_join.log")

script:
args = params.get(subworkflow).get("fastq_join_args")
join_mode = params.get(subworkflow).get("join_mode")
paired_ends = (reads.size() == 2)
"""
fastq_join_version=\$(fastq-join 2>&1 >/dev/null | head -2 | tail -n 1 | grep -o "[0-9.]*")


if [ "${join_mode}" == "separate" ] && [ $paired_ends == true ]; then
    echo "No read merging selected" > fastq_join.log
    fastq2fasta.py ${reads[0]} > FastQtoFasta_${sample_name}_R1.fasta
    fastq2fasta.py ${reads[1]} > FastQtoFasta_${sample_name}_R2.fasta
elif [ $paired_ends == true ]; then
    fastq-join $args $reads -o joined. > fastq_join.log
    force_join.py -1 joined.un1 -2 joined.un2 --mode ${join_mode} -o force_joined.fastq >> fastq_join.log

    cat joined.join force_joined.fastq > joined.fastq
    fastq2fasta.py joined.fastq > FastQtoFasta_${sample_name}.fasta
else
    fastq2fasta.py $reads > FastQtoFasta_${sample_name}.fasta
    echo "Skipped, single end input" > fastq_join.log
fi

cp versions_prev.json versions.json
bio_tool_version_manager add -t fastq-join --tool_version \$fastq_join_version -p '$args' -f versions.json


"""
}

process DEREP {
conda "${projectDir}/envs/default.yml"
tag "5/6id$process_id"
//scratch true

input:
tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(joined_reads), file(versions), file("dummy.log")

output:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file("Dereplicate_*.fasta"), file(versions), file("dereplicate.log")

script:
"""
for fasta_file in $joined_reads; do
	output_file=Dereplicate_\${fasta_file%%FastQtoFasta_}
	dereplicate.py -i \$fasta_file > \$output_file 2>> dereplicate.log
done
"""
}

process BLASTN {
//scratch true
cpus params.blast_threads
conda "${projectDir}/envs/default.yml"
tag "6/6id$process_id"

input:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file(derep_reads), file("versions_prev.json"), file("dummy.log")

output:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file("BlastN*.out*"), file("Report_*.csv"), file("versions.json"), file(derep_reads), file("identified_sequence_ids.csv")

script:
db_path = params.get(subworkflow).get("db_path")
min_perc_identity = params.get(subworkflow).get("min_perc_identity")
dust = params.get(subworkflow).get("blast_dust")
method = params.get(subworkflow).get("blast_method")?:"blastn"
join_mode = params.get(subworkflow).get("join_mode")
db_version = params.get(subworkflow).get("db_version")
min_sequence_length = params.get(subworkflow).get("blast_min_length")?:"1"
"""
blast_version=\$(blastn -version | head -1 | grep -o "[0-9.]*\\+*")

file=BlastN_${sample_name}_\$(basename $db_path).out

if [ "${db_version}" == null ]; then
    if [ -f "${db_path}.version" ]; then
        db_version=\$(cat ${db_path}.version)
    else
        db_version="unknown"
    fi
else
    db_version="${db_version}"
fi


for asv_file in *.fasta; do
    filter_by_length.py -i "\${asv_file}" --min_len $min_sequence_length -o "\${asv_file}.blastinput"
    file=BlastN_\${asv_file%%.fasta}_\$(basename $db_path).out
    blastn -query "\${asv_file}.blastinput" -db $db_path ${dust ? "-dust yes" : "-dust no"} -evalue 0.0001 -max_target_seqs 20 -outfmt '6  qseqid sseqid pident gaps evalue bitscore stitle qstart qend' -out \$file -task ${method} -num_threads ${params.blast_threads} -perc_identity $min_perc_identity
    sed -i '1i qseqid\tsseqid\tpident\tgaps\tevalue\tbitscore\tstitle\tqstart\tqend' \$file
done


cp versions_prev.json versions.json
bio_tool_version_manager add -t blast --tool_version "\$blast_version" -p='-task ${method} ${dust ? "-dust yes" : "-dust no"} -max_target_seqs 20 -evalue 0.0001 -perc_identity $min_perc_identity' -f versions.json --db_name "\$(basename $db_path)" --db_version "\$db_version"

process_blast.py -i . -p $min_perc_identity -d "$subworkflow (version=\$db_version) pipeline_version=${workflow.manifest.version}" ${join_mode=="force" ? "--force_joined" : ""} > Report_${sample_name}_${subworkflow}.csv

#always create file for optional output / filtering is happening later
if [ ! -f "identified_sequence_ids.csv" ]; then
    touch identified_sequence_ids.csv
fi
"""
}

process SPLIT_JOINED {
// when join_mode == "force" this process splits asvs/derep sequences in R1 and R2 before BLASTN step
conda "${projectDir}/envs/default.yml"

input:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file(derep_reads), file(versions), file(logfile)

output:
tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file("*.fasta"), file(versions), file(logfile)

script:
"""
split_force_joined.py $derep_reads
"""

}

process CREATE_REPORT {
conda "${projectDir}/envs/default.yml"
publishDir "${params.report_dir}/${folder}/${subworkflow.contains('custom') ? 'custom' : subworkflow}/zip", mode: "copy", overwrite: true, pattern: "*.zip"
publishDir "${params.report_dir}/${folder}/${subworkflow.contains('custom') ? 'custom' : subworkflow}/", mode: "copy", overwrite: true, pattern: "Report*"

stageInMode = 'copy'
tag "6/6id$process_id"
input:
	tuple val(process_id), val(sample_id), val(folder), val(sample_name), val(subworkflow), file("*")
output:
	tuple val(process_id), val(sample_id), val(folder), val(subworkflow), path("${sample_name}*.zip"), path("Report*"),  path("versions.json")
script:
min_perc_identity = params.get(subworkflow).get("min_perc_identity")
"""
	total="\$(grep 'Total read.*s processed:' cutadapt.log | sed 's~,~~g;')"
	cutadapt_line="cutadapt: \$(grep 'with adapter[s]*:' cutadapt.log | sed 's~,~~g;s~\\.~,~g')"
	if [ -f fastq_join.log ]; then
		if [ \$(grep -c "Total joined" fastq_join.log) -gt 0 ]; then
			fastq_join_line="fastq-join: \$(grep 'Total joined' fastq_join.log)"
		else
			fastq_join_line="fastq-join: \$(cat fastq_join.log)"
		fi
	fi

	report_name="Report_${sample_name}-${process_id}.csv"

	cat Report_* > "\$report_name"

	if [ -f chopper.log ]; then
		cat chopper.log >> "\$report_name"
	else
		echo \$total | sed 's~processed~FASTQ~' >> "\$report_name"
	fi
	echo \$cutadapt_line >> "\$report_name"
	if [ -f trimmomatic.log ]; then
		trimmomatic_line="trimmomatic: \$(grep -o 'Surviving: [0-9]*' trimmomatic.log)"
		echo \$trimmomatic_line >> "\$report_name"
	fi
	#echo \$fastq_join_line >> "\$report_name"
	if [ -f dereplicate.log ]; then
		cat dereplicate.log >> "\$report_name"
	fi
	if [ -f dada2.log ]; then
		cat dada2.log >> "\$report_name"
	fi
	
	# fix output file to utf-8 format and add "BOM"-Header for MS-Software recognition of encoding
        iconv -t utf-8 -f utf-8 -o .report.tmp "\$report_name"
	printf '\\xEF\\xBB\\xBF' | cat - .report.tmp > "\$report_name"

	for file in Dereplicate_*${sample_name}.fasta ${sample_name}_asvs.fasta ${sample_name}_asvs_R{1,2}.fasta; do
		if [ -f "\$file" ]; then
			reduced_file="\${file%%.fasta}_size_filtered.fasta"
			filter_by_size.py -i "\$file" -c 999 -o "\$reduced_file"
			reduced_file2="\${reduced_file%%.fasta}_nonperfect_hits.fasta"
			filter_by_identity.py -i "\$reduced_file" --max 0.99 --min ${min_perc_identity} -o "\$reduced_file2"
		fi
	done

	output_maindir="${params.report_dir}/${folder}/${subworkflow.contains('custom') ? 'custom' : subworkflow}"
	
	for file in *_size_filtered.fasta; do
		if [ -f "\$file" ]; then
			mkdir -p "\${output_maindir}/size_filtered"
			cp "\$file" "\${output_maindir}/size_filtered"
		fi
	done
	for file in *_nonperfect_hits.fasta; do
        	if [ -f "\$file" ]; then
                	mkdir -p "\${output_maindir}/nonperfect_hits"
	                cp "\$file" "\${output_maindir}/nonperfect_hits"
        	fi
	done
	for file in *unclassified_representatives.fasta; do
		if [ -f "\$file" ]; then
			mkdir -p "\${output_maindir}/unclassified"
			cp "\$file" "\${output_maindir}/unclassified"
		fi
	done
	

	zip "${sample_name}-${process_id}.zip" \$(ls | grep -v "Report_.*${subworkflow}.csv")
"""
}

process DADA2 {
conda "${projectDir}/envs/dada2.yml"
cpus params.dada2_threads
tag "4/6id$process_id"
input:
	tuple val(process_id), val(sample_id), val(sample_name), val(subworkflow), file(reads), file("versions_prev.json"), file("dummy.log")
output:
	tuple val(process_id), val(sample_id), val(sample_name),  val(subworkflow), file("*asvs*.fasta"), file("versions.json"), file("dada2.log")
script:
min_length = params.get(subworkflow).get("min_length", 50)
max_length = params.get(subworkflow).get("max_length", 500)
max_mismatch = params.get(subworkflow).get("max_mismatch", 2)
remove_chimeras = params.get(subworkflow).get("remove_chimeras", false)
max_ee = params.get(subworkflow).get("max_ee", 5)
join_mode = params.get(subworkflow).get("join_mode")
paired_ends = (reads.size() == 2)
"""
	dada_version=\$(dada_version.R)
	dada_params="--max_ee $max_ee --min_length $min_length --max_length $max_length --max_mismatch $max_mismatch ${remove_chimeras ? "--remove_chimeras" : ""} ${join_mode ? "--join_mode ${join_mode}" : ""}" 
	dada.R -s $sample_name ${paired_ends ? "--read1 ${reads[0]} --read2 ${reads[1]}" : "--read1 ${reads}"} --threads $task.cpus \$dada_params
	
	cp versions_prev.json versions.json
	bio_tool_version_manager add -t dada2 --tool_version "\$dada_version" -p="\$dada_params" -f versions.json 
	
	
	for field in \$(seq 2 13) 17 18; do
		cut -f \$field *_denoising_report.txt | tr "\\n" ";"
		echo ""
	done | sed 's~^~dada2 ~;s~\\.~+~g;s~,~.~g;s~\\+~,~g' > dada2.log
"""
}


process BCL2FASTQ {
conda 'dranew::bcl2fastq'
scratch true
maxForks 1

input:
	tuple val(seqrun_id), val(rundir)
output:
	tuple val(seqrun_id), path("demux_new/*.fastq.gz")

script:
"""
  cp $rundir/SampleSheet.csv .
  sed -i 's/ -/-/g;s/- /-/g;' SampleSheet.csv
  bcl2fastq -R $rundir -i $rundir/Data/Intensities/BaseCalls/ -o "demux_new" --sample-sheet SampleSheet.csv --interop-dir . --stats-dir . --reports-dir . --barcode-mismatches 0
"""
}

process SWARM {
    conda "${projectDir}/envs/default.yml"
    cpus 2
    errorStrategy "ignore"
    input:
         tuple val(process_id), val(sample_id), file(asvs), file("identified_sequence_ids.csv"), file("versions_prev.json")
    output:
         tuple val(process_id), val(sample_id), file("*_representatives.fasta"), file("versions.json"), file("swarm.log")

    script:
    """
    swarm -v 2> swarm.version
    swarm_version=\$(head -1 swarm.version | cut -f2 -d" ")
    extract_unclassified.py -l identified_sequence_ids.csv -i .
    for asv_file in *_unclassified.fasta; do
        if [ ! -f \$asv_file ]; then
            echo "no unidentified sequences"
            break
        fi
        file=\${asv_file%%.fasta}
	dereplicate.py -i \$asv_file > \${file}_derep.fasta
        swarm -d 5 -z \${file}_derep.fasta -w \${file}_representatives.fasta -o swarm.log -t ${task.cpus}
	filter_by_size.py -i \${file}_representatives.fasta # apply min cluster size of 100
    done

    cp versions_prev.json versions.json
    bio_tool_version_manager add -t swarm --tool_version "\$swarm_version"  -p='-d 5 -z <input> -w <output>' -f versions.json
    """
}

