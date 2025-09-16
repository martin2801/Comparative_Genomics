import os
import pandas as pd
import re
import pprint

os.chdir("/Users/martinsenekowitsch/Documents/FH/Comparative Genomics/PROJECT")
genomes_dir = "dataflow/01-genomes/"
out_blast_dir = "dataflow/04-blast-out/"
orfs_dir = "dataflow/02-orfs/"
compiled_dir = "dataflow/05-compiled-files/"
muscle_dir = "dataflow/06-muscle/"
tree_dir = "dataflow/07-trees/"

col_headers = ["qseqid", "sseqid", "pident", "sstart", "send", "qstart", "qend", "evalue", "bitscore", "qlen", "length"]

# Select gene sets for gene files
output_files = sorted([f for f in os.listdir(out_blast_dir) if f.endswith('genes.txt')])
list_df_tmp = []

print(output_files)

for output_file in output_files:
    print("Start with new file")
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
print(df_blast_clean_metrics)
# Calculate n_genomes_hit
df_blast_clean_metrics['n_genomes_hit'] = df_blast_clean_metrics.groupby('qseqid')['subject_genes_file'].transform('nunique')

# Calculate mean_pident
df_blast_clean_metrics['mean_pident'] = df_blast_clean_metrics.groupby('qseqid')['pident'].transform('mean')
print("Dataframe with n_genomes_hit and mean_pident:")
print(df_blast_clean_metrics)

df_blast_clean_metrics = df_blast_clean_metrics.sort_values('n_genomes_hit', ascending=False)
print("Dataframe with n_genomes_hit and mean_pident:")
print(df_blast_clean_metrics)


# Select gene sets: n_genomes_hit == 10 and bottom 5 by mean_pident
df_blast_clean_select_gene_sets = (
    df_blast_clean_metrics[df_blast_clean_metrics['n_genomes_hit'] == 10]
    .loc[:, ['qseqid', 'mean_pident', 'query_genes_file']]
    .drop_duplicates()
    .sort_values('mean_pident', ascending=False)
    .tail(5)
)
print("Dataframe with n_genomes_hit == 10 and bottom 5 by mean_pident:")
print(df_blast_clean_select_gene_sets)

top_gene_sets = {}
# Print out gene sets for each top gene
for gene in df_blast_clean_select_gene_sets['qseqid'].unique():
    single_gene_set_blast_df = (
        df_blast_clean_metrics[df_blast_clean_metrics['qseqid'] == gene]
        .loc[:, ['qseqid', 'sseqid']]
        .drop_duplicates()
    )
    # You need to compile fasta files with these sets of homologous genes
    gene_set = single_gene_set_blast_df['sseqid'].unique().tolist()
    #print(gene_set)
    # Fill top_gene_sets dictionary with qseqid and gene_set
    top_gene_sets[gene] = gene_set

print(f'Top gene sets are: {top_gene_sets}')

    # Open orfs-dir, look for file, that isnt query_genes_file and ends with .fna
    # Open orf file and look for gene, if found, copy sequence to a new file
    # Write to a new file in compiled_dir

for qgene, sgene in top_gene_sets.items():
    print(f'qgene is: {qgene}')
    for item in sgene:
        print(f'sgene is: {item}')
        for file in os.listdir(orfs_dir):
            if file.endswith('.fna'):
                with open(os.path.join(orfs_dir, file), 'r') as f:
                    file_content = f.readlines()
                    for i, line in enumerate(file_content):
                        if re.search(r'\b' + re.escape(item) + r'\b', line):
                            # print(line)
                            # print(file)
                            with open(os.path.join(compiled_dir, qgene + '_gene.fna'), 'a') as out:
                                organism = "_".join(file.split("_")[0:2])
                                # print(organism)
                                out.write(">" + organism + " " + line.lstrip(">"))
                                # Write the entire sequence beneath the matching line
                                for seq_line in file_content[i+1:]:
                                    if seq_line.startswith('>'):
                                        break
                                    out.write(seq_line)

#----------------------------------------------------------------------------------------------------------------

# Select gene sets for protein files
output_files = sorted([f for f in os.listdir(out_blast_dir) if f.endswith('proteins.txt')])
list_df_tmp = []

print(output_files)

for output_file in output_files:
    print("Start with new file")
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
print(df_blast_clean_metrics)
# Calculate n_genomes_hit
df_blast_clean_metrics['n_genomes_hit'] = df_blast_clean_metrics.groupby('qseqid')['subject_genes_file'].transform('nunique')

# Calculate mean_pident
df_blast_clean_metrics['mean_pident'] = df_blast_clean_metrics.groupby('qseqid')['pident'].transform('mean')
print("Dataframe with n_genomes_hit and mean_pident:")
print(df_blast_clean_metrics)

df_blast_clean_metrics = df_blast_clean_metrics.sort_values('n_genomes_hit', ascending=False)
print("Dataframe with n_genomes_hit and mean_pident:")
print(df_blast_clean_metrics)

# Select gene sets: n_genomes_hit == 10 and bottom 5 by mean_pident
df_blast_clean_select_gene_sets = (
    df_blast_clean_metrics[df_blast_clean_metrics['n_genomes_hit'] == 10]
    .loc[:, ['qseqid', 'mean_pident', 'query_genes_file']]
    .drop_duplicates()
    .sort_values('mean_pident', ascending=False)
    .tail(5)
)
print("Dataframe with n_genomes_hit == 10 and bottom 5 by mean_pident:")
print(df_blast_clean_select_gene_sets)

top_prot_sets = {}
# Print out gene sets for each top gene
for gene in df_blast_clean_select_gene_sets['qseqid'].unique():
    single_gene_set_blast_df = (
        df_blast_clean_metrics[df_blast_clean_metrics['qseqid'] == gene]
        .loc[:, ['qseqid', 'sseqid']]
        .drop_duplicates()
    )
    # You need to compile fasta files with these sets of homologous genes
    gene_set = single_gene_set_blast_df['sseqid'].unique().tolist()
    #print(gene_set)
    # Fill top_prot_sets dictionary with qseqid and gene_set
    top_prot_sets[gene] = gene_set

print(f'Top gene sets are: {top_prot_sets}')

    # Open orfs-dir, look for file, that isnt query_genes_file and ends with .fna
    # Open orf file and look for gene, if found, copy sequence to a new file
    # Write to a new file in compiled_dir

for qgene, sgene in top_prot_sets.items():
    print(f'qgene is: {qgene}')
    for item in sgene:
        print(f'sgene is: {item}')
        for file in os.listdir(orfs_dir):
            if file.endswith('.faa'):
                with open(os.path.join(orfs_dir, file), 'r') as f:
                    file_content = f.readlines()
                    for i, line in enumerate(file_content):
                        if re.search(r'\b' + re.escape(item) + r'\b', line):
                            # print(line)
                            # print(file)
                            with open(os.path.join(compiled_dir, qgene + '_protein.faa'), 'a') as out:
                                organism = "_".join(file.split("_")[0:2])
                                # print(organism)
                                out.write(">" + organism + " " + line.lstrip(">"))
                                # Write the entire sequence beneath the matching line
                                for seq_line in file_content[i+1:]:
                                    if seq_line.startswith('>'):
                                        break
                                    out.write(seq_line)

# -5)--------------------------------------------------------------------------------------------------------------

# run muscle on the compiled gene files

# get a list of the compiled gene and protein files
gene_files_list = [f for f in os.listdir(compiled_dir) if f.endswith('_gene.fna')]
prot_files_list = [f for f in os.listdir(compiled_dir) if f.endswith('_protein.faa')]

for gene_file in gene_files_list:
    gene_path = os.path.join(compiled_dir, gene_file)
    gene_prefix = gene_file.split(".fna")[0]
    muscle_output_path = os.path.join(muscle_dir, gene_prefix + "_aligned.fna")
    command3 = f'muscle -align {gene_path} -output {muscle_output_path}'
    if not os.path.exists(muscle_output_path):
        print("Running command:")
        print(command3)
        os.system(command3)

for prot_file in prot_files_list:
    prot_path = os.path.join(compiled_dir, prot_file)
    prot_prefix = prot_file.split(".faa")[0]
    muscle_output_path = os.path.join(muscle_dir, prot_prefix + "_aligned.fna")
    command4 = f'muscle -align {prot_path} -output {muscle_output_path}'
    if not os.path.exists(muscle_output_path):
        print("Running command:")
        print(command4)
        os.system(command4)

# -6)--------------------------------------------------------------------------------------------------------------
# Construct phylogenetic tree with IQ-TREE

# get a list of the compiled gene and protein files
al_gene_files_list = [f for f in os.listdir(muscle_dir) if f.endswith('_gene_aligned.fna')]
al_prot_files_list = [f for f in os.listdir(muscle_dir) if f.endswith('_protein_aligned.fna')]

# Construct phylogenetic tree with IQ-TREE for gene files
for al_gene_file in al_gene_files_list:
    al_gene_path = os.path.join(muscle_dir, al_gene_file)
    gene_prefix = al_gene_file.split("_aligned.fna")[0]
    output_prefix = os.path.join(tree_dir, gene_prefix + "_tree")
    command5 = f'iqtree -s {al_gene_path} -st AA -m TEST -bb 1000 -alrt 1000 -pre {output_prefix}'
    if not os.path.exists(output_prefix + ".nwk"):
        print("Running command:")
        print(command5)
        os.system(command5)

# Construct phylogenetic tree with IQ-TREE for protein files
for al_prot_file in al_prot_files_list:
    al_prot_path = os.path.join(muscle_dir, al_prot_file)
    prot_prefix = al_prot_file.split("_aligned.fna")[0]
    output_prefix = os.path.join(tree_dir, prot_prefix + "_tree")
    command6 = f'iqtree -s {al_prot_path} -st AA -m TEST -bb 1000 -alrt 1000 -pre {output_prefix}'
    if not os.path.exists(output_prefix + ".nwk"):
        print("Running command:")
        print(command6)
        os.system(command6)

# Concatenate all compiled gene and protein files into a single file
# Gene files:
output_file = os.path.join(compiled_dir, "all_genes.fna")

# Read sequences and group by headers
sequences = {}
for gene_file in os.listdir(compiled_dir):
    if gene_file.endswith('_gene.fna'):

        with open(os.path.join(compiled_dir, gene_file), 'r') as infile:
            for line in infile:
                if line.startswith('>'):
                    header = line.strip().split()[0]
                    if header not in sequences:
                        sequences[header] = []
                else:
                    sequences[header].append(line.strip())  # Append sequence lines to the list


# Write sequences to file
with open(output_file, 'w') as outfile:
    for header, seq in sequences.items():
        outfile.write(header + '\n')
        outfile.write(''.join(seq) + '\n')

#For protein files:
output_file = os.path.join(compiled_dir, "all_proteins.faa")

# Read sequences and group by headers
sequences = {}
for protein_file in os.listdir(compiled_dir):
    if protein_file.endswith('_protein.faa'):

        with open(os.path.join(compiled_dir, protein_file), 'r') as infile:
            for line in infile:
                if line.startswith('>'):
                    header = line.strip().split()[0]
                    if header not in sequences:
                        sequences[header] = []
                else:
                    sequences[header].append(line.strip())  # Append sequence lines to the list

# Write sequences to file
with open(output_file, 'w') as outfile:
    for header, seq in sequences.items():
        outfile.write(header + '\n')
        outfile.write(''.join(seq) + '\n')

# Run muscle for the concatenated gene and protein files
gene_path = os.path.join(compiled_dir, "all_genes.fna")
prot_path = os.path.join(compiled_dir, "all_proteins.faa")
muscle_gene_output_path = os.path.join(muscle_dir, "all_genes_aligned.fna")
muscle_prot_output_path = os.path.join(muscle_dir, "all_proteins_aligned.faa")

command7 = f'muscle -align {gene_path} -output {muscle_gene_output_path}'
command8 = f'muscle -align {prot_path} -output {muscle_prot_output_path}'
if not os.path.exists(muscle_gene_output_path):
    print("Running command:")
    print(command7)
    os.system(command7)
if not os.path.exists(muscle_prot_output_path):
    print("Running command:")
    print(command8)
    os.system(command8)

# Construct phylogenetic tree with IQ-TREE for concatenated gene and protein files

# For gene files
output_prefix = os.path.join(tree_dir, "all_genes_tree")
command9 = f'iqtree -s {muscle_gene_output_path} -st DNA -m TEST -bb 1000 -alrt 1000 -pre {output_prefix}'
if not os.path.exists(output_prefix + ".nwk"):
    print("Running command:")
    print(command9)
    os.system(command9)

# For protein files
output_prefix = os.path.join(tree_dir, "all_proteins_tree")
command10 = f'iqtree -s {muscle_prot_output_path} -st AA -m TEST -bb 1000 -alrt 1000 -pre {output_prefix}'
if not os.path.exists(output_prefix + ".nwk"):
    print("Running command:")
    print(command10)
    os.system(command10)





# -7)--------------------------------------------------------------------------------------------------------------





