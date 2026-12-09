#!/usr/bin/env python
import argparse
import pandas as pd
import os.path
from Bio import SeqIO
from analyses_config import file_exists, is_file_empty


def main():
    ################################################################################
    parser = argparse.ArgumentParser(description="Load blast and coverage stats summary")
    parser.add_argument("--fasta", type=str, required=True, help='provide fasta file')
    parser.add_argument("--sample_name", type=str, required=True, help='provide sample name')
    parser.add_argument("--hmmscan", type=str, required=True, help='provide hmmscan results')
    parser.add_argument("--genomad", type=str, required=True, help='provide genomad results')
    parser.add_argument("--blast", type=str, required=False, help='provide output file name')
    args = parser.parse_args()
    fasta_file = args.fasta
    sample_name = args.sample_name
    genomad = args.genomad
    hmmscan = args.hmmscan
    blast = args.blast
    
    if file_exists(fasta_file) and not is_file_empty(fasta_file):
        fasta_df = fasta_to_dataframe(fasta_file)
    else:
        fasta_df = pd.DataFrame(columns=["seq_name", "contig_seq"])

    if file_exists(genomad) and not is_file_empty(genomad):
        
        genomad_results = pd.read_csv(genomad, sep="\t", header=0)
        merged_df = pd.merge(fasta_df, genomad_results, on = ['seq_name'], how = 'outer')


    if file_exists(hmmscan) and not is_file_empty(hmmscan):
        
        hmmscan_results = pd.read_csv(hmmscan, sep="\t", header=0)
        merged2_df = pd.merge(merged_df, hmmscan_results, 
                              left_on = ['seq_name'], 
                              right_on = ['query_name'],
                              how = 'outer')
        
    if file_exists(blast) and not is_file_empty(blast):
        
        blast_results = pd.read_csv(blast, sep="\t", header=0)
        merged3_df = pd.merge(merged2_df, blast_results, 
                              left_on = ['seq_name'], 
                              right_on = ['qseqid'],
                              how = 'outer')

    num_cols = ["length", "virus_score", "PFAM_total"]
    merged3_df[num_cols] = merged3_df[num_cols].apply(pd.to_numeric, errors="coerce")
    # Force integer columns
    int_cols = ["n_genes", "length", "n_hallmarks", "genetic_code"]
    for col in int_cols:
        merged3_df[col] = pd.to_numeric(merged3_df[col], errors="coerce").astype("Int64")

    rows_to_check = ["PFAM_total", "virus_score"]

    merged3_df_filt = merged3_df[
        ~(merged3_df[rows_to_check].fillna(0).eq(0).all(axis=1))
    ]
    #consider filtering the unclassified hits, as these are likely to be false positives?
    merged3_df_filt = merged3_df_filt[
        ~merged3_df_filt["taxonomy"].str.lower().str.contains("caudoviricetes|iridoviridae|retroviridae|paramyxoviridae", na=False)
    ]
    merged3_df_filt = merged3_df_filt[merged3_df_filt["length"] >= 500]
    merged3_df_filt = merged3_df_filt[merged3_df_filt["virus_score"] >= 0.99]
    #Keep contigs with no blast hit, or only a low-identity hit (pident < 90).
    merged3_df_filt = merged3_df_filt[
        merged3_df_filt["sacc"].isna()
        | (merged3_df_filt["sacc"].str.strip() == "")
        | (pd.to_numeric(merged3_df_filt["pident"], errors="coerce").fillna(0) < 90)
    ]


    merged3_df_filt["ORFs"] = merged3_df_filt["ORFs"].fillna("NA")

    # Convert RdRp to numeric (True=1, False=0)
    merged3_df_filt["RdRp"] = (
        merged3_df_filt["RdRp"]
        .fillna(False)
        .astype(bool)
        .astype(int)
    )

    # Drop low-confidence unclassified contigs lacking ORFs and RdRp support.
    orfs_numeric = pd.to_numeric(merged3_df_filt["ORFs"], errors="coerce").fillna(0)
    merged3_df_filt = merged3_df_filt[
        ~(
            merged3_df_filt["taxonomy"].str.strip().str.lower().eq("unclassified")
            & orfs_numeric.eq(0)
            & merged3_df_filt["RdRp"].eq(0)
        )
    ]

    # FORCE correct dtypes before sorting
    merged3_df_filt["virus_score"] = pd.to_numeric(
        merged3_df_filt["virus_score"], errors="coerce"
    ).fillna(0)

    merged3_df_filt["PFAM_total"] = pd.to_numeric(
        merged3_df_filt["PFAM_total"], errors="coerce"
    ).fillna(0)


    final_columns_filt = ["seq_name", "contig_seq", "length", "n_genes", "genetic_code", "virus_score", "n_hallmarks", "marker_enrichment", "taxonomy", "ORFs", "RdRp", "PFAM_total"]

    merged3_df_filt = merged3_df_filt[final_columns_filt]
    merged3_df_filt.sort_values(
        by=["virus_score", "RdRp", "PFAM_total"],
        ascending=[False, False, False],
        inplace=True
    )

    output_file = f"{sample_name}_novel_virus_candidates.tsv"
    merged3_df_filt.to_csv(output_file, index=False, sep="\t")

  
# Function to convert FASTA file to DataFrame
def fasta_to_dataframe(fasta_file):
    records = SeqIO.parse(fasta_file, "fasta")
    
    # List to hold the sequence data
    data = []
    
    for record in records:
        # Append ID and sequence to the list
        data.append([record.id, str(record.seq)])
    
    # Create a DataFrame
    df = pd.DataFrame(data, columns=["seq_name", "contig_seq"])
    return df

if __name__ == "__main__":
    main()