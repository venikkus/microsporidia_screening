import glob
import os
import scripts.utils as utils

SAMPLE_ID = config["id"]
ASSEMBLY_NAME = config.get("assembly", f"{SAMPLE_ID}_genomic")
BUSCO_LIB = config.get("busco_lib", "eukaryota_odb12")

rule all:
    input:
        f"input_reads/{SAMPLE_ID}.fna",
        f"alignment/{SAMPLE_ID}_abundance.tsv",
        f"maxbin_output/{SAMPLE_ID}/{SAMPLE_ID}.summary",
        f"busco_output/{SAMPLE_ID}/done",
        f"busco_output/{SAMPLE_ID}/all_buscos_copied.ok"
rule download_genome:
    output:
        fasta = "input_reads/{id}.fna",
        gz = "input_reads/{id}.fna.gz"
    params:
        url = lambda wildcards: utils.gcf_url(wildcards, config)
    shell:
        """
        wget -c {params.url} -O {output.gz}
        gunzip -c {output.gz} > {output.fasta}
        """

rule simulate_abundance:
    input:
        "input_reads/{id}.fna"
    output:
        abundance="alignment/{id}_abundance.tsv",
        coverage="maxbin_output/{id}_coverage.tsv"
    script:
        "scripts/simulate_abundance.py"

rule maxbin:
    input:
        contigs = "input_reads/{id}.fna",
        abund = "alignment/{id}_abundance.tsv"
    output:
        summary = "maxbin_output/{id}/{id}.summary"
    threads: 8
    resources:
        mem_mb=32000
    shell:
        """
        mkdir -p maxbin_output/{wildcards.id}
        run_MaxBin.pl -contig {input.contigs} -abund {input.abund} -out maxbin_output/{wildcards.id}/{wildcards.id}
        """

rule busco_all_bins:
    input:
        summary = "maxbin_output/{id}/{id}.summary"
    output:
        touch("busco_output/{id}/done")
    params:
        lineage = lambda wildcards: f"busco/{BUSCO_LIB}"
    threads: 16
    resources:
        mem_mb=64000
    script:
        "scripts/busco_all_bins.py"

rule collect_busco_results:
    input:
        "busco_output/{id}/done"
    output:
        touch("busco_output/{id}/all_buscos_copied.ok")
    shell:
        """
        mkdir -p busco_output/{wildcards.id}/all_buscos
        for f in busco_output/{wildcards.id}/run_*/short_summary.*.txt; do
            cp "$f" busco_output/{wildcards.id}/all_buscos/
        done
        """