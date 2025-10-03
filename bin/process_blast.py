#!/usr/bin/env python

import sys
import argparse
import pandas as pd
import re
import os

parser = argparse.ArgumentParser(description="Process BLAST table to create report")
parser.add_argument('-i', dest='input', help="directory to blast output tables (.out-extension)", required=True)
parser.add_argument('-p', '--min_perc_identity', dest='min_perc_identity', help="minimum percentage identity filter [0.97]", default=0.97)
parser.add_argument('-d', '--description', dest='description', help="additional description for the report (e.g. version, db used..)", required=False)
parser.add_argument('--force_joined', action='store_true', default=False, required=False)

args = parser.parse_args()

def aggregate_multihits(series: pd.Series) -> str:
    """
    used with pandas.DataFrame.groupby.agg
    specially helpful if entire species tree is provided (e.g. MIDORI2 db was used)
    returns last common ancestor if tree, else returns unique items + multispecies tag
    """
    series = pd.Series(series.unique()) # no use for duplicated entries after this stage
    best_matches = series.str.split(";", expand=True).iloc[:,1:]
    uniq = "MULTISPECIES: root"
    n_equal = str(len(series.unique()))
    equal = ", ".join(series.unique())
    if len(equal) > 175: # avoid max length violation in database field "taxonomy"
        equal = equal[:175]+"..."
    if len(series) > 1: # handle multiple best hits on species level
        equal = f"MULTISPECIES ({n_equal}): " + equal
    for c in best_matches.columns: # handle multispecies on lower taxonomic levels
        uniq = best_matches[c].unique()
        n_uniq = len(series.unique())
        if len(uniq) > 1:
            return f"MULTISPECIES ({n_uniq}):" + equal
        elif uniq[0] == "Chloroplast":
            return uniq[0]
        elif uniq[0] == "Mitochondria":
            return uniq[0]
        equal = uniq[0]
    return equal

def aggregate_splitted_hits(df):
    df["length"] = df["qend"] - df["qstart"]
    df["matches"] = df["length"] * df["pident"]
    df_grouped = df.groupby(["qseqid","sseqid","stitle"]).agg({
        'bitscore':'sum', 'length':'sum', 'matches':'sum','evalue':'mean', 'gaps':'sum'})
    df_grouped["pident"] = (df_grouped["matches"]/df_grouped["length"]).round(2)
    df_grouped["evalue"] = df_grouped["evalue"].apply(lambda i: f'{i:.2g}'.replace(".",",")) 
    df = df_grouped.reset_index()
    return df[["qseqid","sseqid","pident","gaps","evalue","bitscore","stitle"]]


def extract_cluster_size(s: str):
    if ";size=" in s:
        _, counts = s.split(";size=")
        counts = int(counts.replace(";",""))
        return counts
    else:
        counts = int(re.findall("\((.*)\)", s)[0])
        return counts


def process_blast_output(df, min_perc_identity=0.97, description="", inputfile=None):

    if df.empty:
        df = pd.DataFrame([["Keine Übereinstimmungen in Datenbank gefunden",0,"0"]], columns=["Taxonomy {description}","NGS reads","relativer Anteil [%]"])
        return df
    else:
        # derep counts are stored along index in qseqid

        df["derep_counts"] = df["qseqid"].apply(extract_cluster_size)
        df = df.sort_values(by=["qseqid","bitscore"], ascending=[True,False])
        df["stitle"] = df["stitle"].apply(lambda k: " ".join(k.split(" ")[1:]))
        max_score = df.groupby("qseqid")["bitscore"].max()

        # drop duplicates if max score is not equally high, apply perc identity threshold
        mask_max = (df["bitscore"] == df["qseqid"].map(max_score))
        # write best hit per ASV to separate file
        df[mask_max].sort_values("derep_counts", ascending=False).to_csv(f"{inputfile}.onehit.csv", sep=";", index=False, decimal=",")
        mask_pass_filter = mask_max & (df["pident"] >= float(min_perc_identity)*100)

        identified_ids = df[mask_pass_filter]["qseqid"].drop_duplicates()
        if os.path.exists("identified_sequence_ids.csv"):
            identified_ids.to_csv("identified_sequence_ids.csv", header=False, index=False, mode="a")
        else:
            identified_ids.to_csv("identified_sequence_ids.csv", header=False, index=False)

        # apply threshold and mask
        df = df[mask_pass_filter]
        

        # aggregate multiple equally good hits (adding "MULTISPECIES" tag)
        renamer = df.groupby("qseqid").agg(sseqid_new=("stitle", aggregate_multihits))
        df["stitle"] = df["qseqid"].map(renamer["sseqid_new"])
        df = df.drop_duplicates("qseqid")

        # prepare sum df -> sum derep counts by species
        sum_reads = df.groupby("stitle")["derep_counts"].sum()
        sum_reads.name="NGS reads"

        # percentage calculation
        perc = (sum_reads / sum(sum_reads) * 100).apply(lambda k: f"{k:.2f}".replace(".",","))
        perc.name = "relativer Anteil [%]"

        sum_df = pd.concat([sum_reads, perc], axis=1)
        sum_df.index.name="Taxonomy"

        # write sorted output to stdout
        if sum_df.empty:
            data = [[f"Keine Einträge über dem definierten identity-threshold ({float(min_perc_identity)*100}%) in Datenbank gefunden",sum(sum_reads),"100"]]
            sum_df = pd.DataFrame(data, columns=sum_df.reset_index().columns)
            return sum_df.set_index(sum_df.columns[0])
        else:
            return sum_df.sort_values(sum_reads.name, ascending=False)


def main():
    args = parser.parse_args()

    # store relevant files in dict first
    dfs = {}
    for filename in os.listdir(args.input):
        if filename.endswith(".out") and not filename.startswith("."):
            m = re.match(r".*_(R[12])_.*", filename)
            if m:
                index = m.groups()[0]
            else:
                index = "no_group"
            inputfile = os.path.join(args.input, filename)
            try:
                dfs[filename] = pd.read_csv(inputfile, sep="\t")
            except pd.errors.EmptyDataError:
                sys.stderr.write("WARN: empty blast output\n")
                dfs[filename] = pd.DataFrame()

    # if force-joined: concat first an process output later (special step to aggregate splitted hits)
    if args.force_joined:
        df = aggregate_splitted_hits(pd.concat(dfs.values(), ignore_index=True))
        df = process_blast_output(df, args.min_perc_identity, args.description, "BlastN_combined_R1_R2.out")
        report_dfs = {"no_group":df}
    else: #potentially report r1 and r2 separated
        report_dfs = {}
        for filename, df in dfs.items():
            m = re.match(r".*_(R[12])_.*", filename)
            if m:
                index = m.groups()[0]
            else:
                index = "no_group"
            inputfile = os.path.join(args.input, filename)
            report_dfs[index] = process_blast_output(df, args.min_perc_identity, args.description, inputfile)

    if len(report_dfs) > 1:
        df = pd.concat(report_dfs.values(), keys=report_dfs.keys(), axis=1)
        if args.description and df.index.name:
            df.index.name = df.index.name + " " + args.description
        #if not df.empty:
        df.to_csv(sys.stdout, sep=";", decimal=",")

    else:
        _, df = next(iter(report_dfs.items()))
        if args.description and df.index.name:
            df.index.name = df.index.name + " " + args.description
        df.to_csv(sys.stdout, sep=";", decimal=",")

    summen = ";".join([f"{int(v)};100" for v in df.sum(axis=0, numeric_only=True).values])
    print(f"Summe nach Ablauf der Pipeline;{summen}\n")

if __name__ == "__main__":
    main()
