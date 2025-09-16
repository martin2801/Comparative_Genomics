import os
import pandas as pd

out_blast_dir = "dataflow/04-blast-out/"


# Ensure we process files in the same order as in R
output_files = sorted([f for f in os.listdir(out_blast_dir) if f.endswith('.txt')])

col_headers = ["qseqid", "sseqid", "pident", "sstart", "send", "qstart", "qend", "evalue", "bitscore", "qlen", "length"]

list_df_tmp = []

for output_file in output_files:
    input_path = os.path.join(out_blast_dir, output_file)
    
    # Read in the blast output like R: no quoting, strip whitespace from fields
    df_blast_tmp = pd.read_csv(
        input_path,
        sep="\t",
        header=None,
        names=col_headers,
        engine='python',  
        skipinitialspace=True  
    )
        
    # Calculate paln and filter
    df_blast_tmp['paln'] = (df_blast_tmp['length'] / df_blast_tmp['qlen']) * 100
    df_blast_tmp = df_blast_tmp[df_blast_tmp['paln'] > 90]

    # Emulate top_n(n=1, bitscore) with ties
    df_blast_tmp = df_blast_tmp.groupby('qseqid', group_keys=False).apply(lambda g: g[g['bitscore'] == g['bitscore'].max()])

    df_blast_tmp = df_blast_tmp[df_blast_tmp['pident'] > 80]
    df_blast_tmp['file'] = output_file
    
    list_df_tmp.append(df_blast_tmp)


# Combine all dataframes
df_blast_clean_compiled = pd.concat(list_df_tmp, ignore_index=True)

# Separate file into query_genes_file and subject_genes_file
df_blast_clean_metrics = df_blast_clean_compiled.copy()
df_blast_clean_metrics[['query_genes_file', 'subject_genes_file']] = df_blast_clean_metrics['file'].str.split('_VS_', expand=True)
df_blast_clean_metrics['subject_genes_file'] = df_blast_clean_metrics['subject_genes_file'].str.replace('.txt$', '', regex=True)

# Calculate n_genomes_hit
df_blast_clean_metrics['n_genomes_hit'] = df_blast_clean_metrics.groupby('qseqid')['subject_genes_file'].transform('nunique')

# Calculate mean_pident
df_blast_clean_metrics['mean_pident'] = df_blast_clean_metrics.groupby('qseqid')['pident'].transform('mean')

# Select gene sets: n_genomes_hit == 10 and bottom 5 by mean_pident
df_blast_clean_select_gene_sets = (
    df_blast_clean_metrics[df_blast_clean_metrics['n_genomes_hit'] == 10]
    .loc[:, ['qseqid', 'mean_pident']]
    .drop_duplicates()
    .sort_values('mean_pident', ascending=False)
    .tail(5)
)
print("Dataframe with n_genomes_hit == 9 and bottom 5 by mean_pident:")
print(df_blast_clean_select_gene_sets)


# Print out gene sets for each top gene
for gene in df_blast_clean_select_gene_sets['qseqid'].unique():
    single_gene_set_blast_df = (
        df_blast_clean_metrics[df_blast_clean_metrics['qseqid'] == gene]
        .loc[:, ['qseqid', 'sseqid']]
        .drop_duplicates()
    )
    # You need to compile fasta files with these sets of homologous genes
    gene_set = single_gene_set_blast_df['sseqid'].unique().tolist()
    print(gene_set)

# Compile fasta files with these sets of homologous genes
