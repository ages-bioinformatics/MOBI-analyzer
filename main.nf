#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include {
	CUTADAPT;
	TRIMMOMATIC;
	FASTQ_JOIN;
	DEREP;
	DADA2;
	BLASTN;
	CREATE_REPORT;
	BCL2FASTQ;
	SWARM;
	SPLIT_JOINED
} from './modules/illumina.nf'

include {
	AMPLICON_SORT;
	CHOPPER;
} from './modules/nanopore.nf'


def choose_subworkflow(sample_name, subworkflow) {
	if ( subworkflow == null ) {
		return (sample_name =~ /(MB-AMPSEQ[0-9]*).*/)[ 0 ][ 1 ]
	} else {
		return subworkflow
	}
}


readpair_pattern = ~/_L001_R[12]_001\.fastq\.gz.*/

workflow asv_classification {
	take:
		sample_info_channel
		asv_channel
	emit:
		reports_channel
	main:

	BLASTN(asv_channel)

        // cluster unidentified sequences if any (process will fail if no unidentified)
        SWARM(BLASTN.out.map{ it -> [it[0], it[1], it[7], it[8], it[6]] })

        // separate the channels to use latest "version.json" file for optional process "swarm"
        BLASTN.out
                .map{it -> [it[0], it[1], it[4], it[5], it[6]] }
                .join(SWARM.out, by: [0, 1], remainder: true)
                .branch { it ->
                        noswarm: it[5] == null
                        swarm: true
                }
                .set { blast_intermediate }

        blast_intermediate.noswarm
                .map{ it -> it[0..-2].flatten() }
                .concat(blast_intermediate.swarm.map{ it -> [it[0], it[1], it[2], it[3], it[5], it[6], it[7]].flatten() })
                .view()
                .set { blast_output }
		
	sample_info_channel
		.join(blast_output, by: [0,1])
		.map { it -> [it[0], it[1], it[2], it[3], it[4], it[5..-1].flatten()] }
		.set { collected_output }
	CREATE_REPORT(collected_output)
        CREATE_REPORT.out.set {reports_channel}	
}


workflow analyzer {

	take:
		input_channel
	emit:
		reports_channel
	main:
		
	CUTADAPT(input_channel.map { it -> [it[0], it[1], it[2], it[3], it[4], null, "illumina"]}) //remove folder and append illumina as technology

	// main workflow	
	TRIMMOMATIC(CUTADAPT.out)

	// differentiate between dada2 and not dada2 usage
	TRIMMOMATIC.out
		.branch {
			dada2: params.get(it[3]).get("use_dada2")
			derep: true
		}.set { trimmed_ch }
	DADA2(trimmed_ch.dada2)
	FASTQ_JOIN(trimmed_ch.derep)
	DEREP(FASTQ_JOIN.out)

	// concat both sub-routes before blast, but add extra step to
	// those using "force" join_mode
	DADA2.out.concat(DEREP.out)
		.branch {
			forcejoin: params.get(it[3]).get("join_mode")=="force"
			other: true
		}.set { asvs_raw }
	SPLIT_JOINED(asvs_raw.forcejoin)
	asvs_raw.other.concat(SPLIT_JOINED.out).set{blast_input_ch}
	


	// concat all output files for each process_id+sample_id match
	input_channel
		.map { it -> [ it[0], it[1], it[5] ] } // re-add folder info
		.join(CUTADAPT.out.map{it -> [it[0], it[1], it[2], it[3], it[6]] }, by: [0,1])
		.join(TRIMMOMATIC.out.map{it -> [it[0], it[1], it[6]] }, by: [0,1])
		.set { preprocess_report_ch }
	preprocess_report_ch
		.join(DADA2.out.map{it -> [it[0], it[1], it[4], it[6]] }, by: [0,1])
		.set { dada2_report_ch }
	preprocess_report_ch
                .join(FASTQ_JOIN.out.map{it -> [it[0], it[1], it[4], it[6]] }, by: [0,1])
                .join(DEREP.out.map{it -> [it[0], it[1], it[4], it[6]] }, by: [0,1])
		.set { derep_report_ch }
	dada2_report_ch
		.concat(derep_report_ch)
		.view()
		.set { collected_output }

	asv_classification(collected_output, blast_input_ch)
	asv_classification.out.set {reports_channel}
}

workflow analyzer_nanopore {
        take:
                input_channel
        emit:
                reports_channel
        main:

        CHOPPER(input_channel.map{ it -> it[0..-2]}) // remove last entry = folder, not needed
        CUTADAPT(CHOPPER.out.map{ it -> [it[0], it[1], it[2], it[3], it[4], it[5], "nanopore"]}) // trigger nanopore-parameter set
        AMPLICON_SORT(CUTADAPT.out) 

	// collect all output for asv-classification (blast, report) which is same as for illumina workflow
	input_channel
		.map { it -> [ it[0], it[1], it[5] ] } // re-add folder info
		.join(CHOPPER.out.map{it -> [it[0], it[1], it[2], it[3], it[6]] }, by: [0,1])
		.join(CUTADAPT.out.map{it -> [it[0], it[1], it[4], it[6]] }, by: [0,1])
		.join(AMPLICON_SORT.out.map{it -> [it[0], it[1], it[4], it[6]] }, by: [0,1])
		.view()
		.set { collected_output }

	asv_classification(collected_output, AMPLICON_SORT.out)
	asv_classification.out.set { reports_channel }
}


workflow {
	// workflow for input from local filesystem
	// required parameters:
	// --input (should be directory that contains fastq or rundirectory if bcl2fastq is used)
	// --workflow (should be one of the workflows defined in parameters-file
	// --nanopore flag for nanopore mode (experimental)
	// --single flag for single end reads (experimental)
	// --bcl2fastq flag for bcl2fastq demultiplexing before workflow (only for rundirectory input)
	
	main:
	// check if required parameters present
	if (!params.workflow || !params.containsKey(params.workflow)) {
		log.info 'the given workflow name does not exist in config file or no workflow name was provided'
		System.exit(1)
	}

	if (!params.input) {
		log.info 'input parameter is required'
		System.exit(1)
	} else {
		if (!file(params.input).exists()) {
			log.info 'input directory does not exist'
			System.exit(1)
		}
	}
	if (params.nanopore) {
		Channel.fromPath("${params.input}/**/*.fastq*")
			.map { it -> [it.parent.parent.name + "-" + it.parent.name, it.parent.parent.name, it] }
			.groupTuple(by: [0,1])
			.map { it -> [0, it[0], it[0], params.workflow, it[2], it[1]] }
			.set {input_channel}
		//input_channel.view()
		analyzer_nanopore(input_channel)

	} else {

		if (params.bcl2fastq) {
			BCL2FASTQ(Channel.from([[0, params.input]]))
				.transpose()
				.map { it -> [it[0], it[1].name.replaceAll(readpair_pattern, ""), it[1]] }
				.groupTuple(by: [0,1], size: 2, sort: true)
				.filter { ! (it[1] == "Undetermined_S0") }
				.map { it -> [it[0], it[1], it[1], params.workflow, it[2], file(params.input).simpleName] }
				.set { input_channel }
		} else if (params.single) {
			Channel.fromPath("${params.input}/*.f*q.gz")
				.view()
				.map { it -> [0, it.simpleName, it.simpleName, params.workflow, it, file(params.input).simpleName] }
				.set { input_channel }			
		} else {
			Channel.fromFilePairs(["${params.input}/*_{R1,R2}*.f*q.gz", "${params.input}/*_{1,2}*.f*q.gz"])
				.map { it -> [0, it[0], it[0], params.workflow, it[1], file(params.input).simpleName] }
				.set { input_channel }
		}
		input_channel.view()
		analyzer(input_channel)
	}
}
