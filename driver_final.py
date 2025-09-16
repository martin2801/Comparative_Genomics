import os
import pandas as pd
import re

# extension of genome files
genome_ext = ".fna"
protein_ext = ".faa"

# set home directory
os.chdir("/Users/martinsenekowitsch/Documents/FH/Comparative Genomics/PROJECT")

# directories
input_genome_dir = 'dataflow/01-genomes/'
orf_output_dir = 'dataflow/02-orfs/'
blast_db_dir = 'dataflow/03-blast-db/'
blast_output_dir = 'dataflow/04-blast-out/'

#-1)--------------------------------------------------------------------------------------------------------------

#run prodigal on genomes
genomes_list = os.listdir(input_genome_dir)

for genome in genomes_list:
    print(genome)
    if genome.endswith(genome_ext):                                                        # check if the file is a genome file
         with open(os.path.join(input_genome_dir, genome), 'r') as f:
            file_content = f.readlines()
            # for the first line in the file
            for i, line in enumerate(file_content):
                if i == 0:
                    print(line)
                    organism = "_".join(line.split()[1:4])
                    print(organism)
                    break
    if genome.endswith(genome_ext):                                                         # check if the file is a genome file
        genome_path = os.path.join(input_genome_dir, genome)                                # get the path of the genome file
        genome_prefix = organism                                                            # get the prefix of the genome file
        gene_output_path = os.path.join(orf_output_dir, genome_prefix + "_genes.fna")       # get the path of the gene output file
        prot_output_path = os.path.join(orf_output_dir, genome_prefix + "_proteins.faa")    # get the path of the protein output file

        command1 = f'prodigal -i {genome_path} -d {gene_output_path} -a {prot_output_path}' # create the command to run prodigal (nuc and prot)

        if not os.path.exists(gene_output_path) and not os.path.exists(prot_output_path):   # check if the gene output file already exists
            print("Running command:")
            print(command1)                                                                 # print the command
            os.system(command1)                                                            # run the prodigal command


# count and print lines of gene and orf files for sanity check
#os.system(f"wc -l {input_genome_dir}*")
#os.system(f"wc -l {orf_output_dir}*")

#-2)--------------------------------------------------------------------------------------------------------------

# create blast database on gene files
gene_files_list = os.listdir(orf_output_dir)

for gene_file in gene_files_list:
    if gene_file.endswith("_genes.fna"):                                                # check if the file is a gene file
        gene_path = os.path.join(orf_output_dir, gene_file)                             # get the path of the gene file
        #print(gene_path)
        gene_prefix = gene_file.split(".fna")[0]                                        # get the prefix of the gene file
        #print(gene_prefix)
        db_output_path = os.path.join(blast_db_dir, gene_prefix)                        # get the path and name of the blast database output file
        #print(db_output_path)

        command2 = f'makeblastdb -in {gene_path} -dbtype nucl -out {db_output_path}'    # create the command to run makeblastdb

        if not os.path.exists(db_output_path + ".nhr"):                                 # check if the blast database output file already exists
            print("Running command:")
            print(command2)                                                             # print the command
            os.system(command2)                                                         # run the makeblastdb command

# create blast database on protein files
prot_files_list = os.listdir(orf_output_dir)

for prot_file in prot_files_list:
    if prot_file.endswith("_proteins.faa"):                                             # check if the file is a protein file
        prot_path = os.path.join(orf_output_dir, prot_file)                             # get the path of the protein file
        #print(gene_path)
        prot_prefix = prot_file.split(".faa")[0]                                        # get the prefix of the protein file
        #print(gene_prefix)
        db_output_path = os.path.join(blast_db_dir, prot_prefix)                        # get the path and name of the blast database output file
        #print(db_output_path)

        command3 = f'makeblastdb -in {prot_path} -dbtype prot -out {db_output_path}'    # create the command to run makeblastdb
       

        if not os.path.exists(db_output_path + ".phr"):                                 # check if the blast database output file already exists
            print("Running command:")
            print(command3)                                                             # print the command
            os.system(command3)                                                         # run the makeblastdb command

# count and print lines of blast database files for sanity check
#os.system(f"wc -l {blast_db_dir}*")

#-3)--------------------------------------------------------------------------------------------------------------

# run blastn on reference gene file vs all other gene files, without comparing to itself and without comparing to the reversed comparison

# get a list of the reference genome gene files and blast database files
reference_genome_genes_file = sorted([f for f in os.listdir(orf_output_dir) if f.endswith(genome_ext)])
db_files_list = sorted(os.listdir(blast_db_dir))

# loop through the reference genome gene files and blast database files
for file in reference_genome_genes_file:                                            # loop through the reference genome gene files
    reference_genome_genes_file_path = os.path.join(orf_output_dir, file)           # get the path of the reference genome gene file
    reference_genome_gene_prefix = file.split(".fna")[0]                            # get the prefix of the reference genome gene file
    for db_file in db_files_list:                                                   # loop through the blast database files
        if db_file.endswith(".nhr"):                                                # check if the file is a blast database file
            
            db_prefix = db_file.split(".nhr")[0]                                    # get the prefix of the blast database file
            
            #if reference_genome_gene_prefix == db_prefix:                           # check if reference and db are from the same organism
                #continue
            
            db_path = os.path.join(blast_db_dir, db_prefix)                         # get the path of the blast database file

            # get the path of the blast output file and the reversed blast output file, that we want to avoid creating
            blast_output_path = os.path.join(blast_output_dir, reference_genome_gene_prefix + "_VS_" + db_prefix + ".txt")
            reversed_blast_output_path = os.path.join(blast_output_dir, db_prefix + "_VS_" + reference_genome_gene_prefix + ".txt")
            
            # check if the blast output file or the reversed blast output file already exists
            if os.path.exists(blast_output_dir):
                if os.path.exists(reversed_blast_output_path):
                    continue

            # create the command to run blastn
            command4 = f'blastn -query {reference_genome_genes_file_path} -db {db_path} -outfmt "6 qseqid sseqid pident sstart send qstart qend evalue bitscore qlen length" -out {blast_output_path} -num_threads 6 -max_target_seqs 1 -evalue 1e-5'

            # check if the blast output file already exists and run the command
            if not os.path.exists(blast_output_path):
                print("Running command:")
                print(command4)
                os.system(command4)

# run blastp on reference protein file vs all other protein files without comparing to itself and without comparing to the reversed comparison

# get a list of the reference genome protein files and blast database files
reference_genome_proteins_file = sorted([f for f in os.listdir(orf_output_dir) if f.endswith(protein_ext)])
db_files_list = sorted(os.listdir(blast_db_dir))

# loop through the reference genome protein files and blast database files
for file in reference_genome_proteins_file:                                            # loop through the reference genome protein files
    reference_genome_proteins_file_path = os.path.join(orf_output_dir, file)           # get the path of the reference genome protein file
    reference_genome_protein_prefix = file.split(".faa")[0]                            # get the prefix of the reference genome protein file
    for db_file in db_files_list:                                                      # loop through the blast database files
        if db_file.endswith(".phr"):                                                   # check if the file is a blast database file
            
            db_prefix = db_file.split(".phr")[0]                                       # get the prefix of the blast database file
            
            #if reference_genome_protein_prefix == db_prefix:                           # check if reference and db are from the same organism
                #continue                                   
            
            db_path = os.path.join(blast_db_dir, db_prefix)                            # get the path of the blast database file

            # get the path of the blast output file and the reversed blast output file, that we want to avoid creating
            blast_output_path = os.path.join(blast_output_dir, reference_genome_protein_prefix + "_VS_" + db_prefix + ".txt")
            reversed_blast_output_path = os.path.join(blast_output_dir, db_prefix + "_VS_" + reference_genome_protein_prefix + ".txt")

            # check if the blast output file or the reversed blast output file already exists
            if os.path.exists(blast_output_dir):
                if os.path.exists(reversed_blast_output_path):
                    continue
            
            # create the command to run blastp
            command5 = f'blastp -query {reference_genome_proteins_file_path} -db {db_path} -outfmt "6 qseqid sseqid pident sstart send qstart qend evalue bitscore qlen length" -out {blast_output_path} -num_threads 6 -max_target_seqs 1 -evalue 1e-5'


            # check if the blast output file already exists and run the command
            if not os.path.exists(blast_output_path):
                print("Running command:")
                print(command5)
                os.system(command5)

# count and print lines of blast output files for sanity check
os.system(f"wc -l {blast_output_dir}*")

# count and print the number of blast output files
os.system(f"ls {blast_output_dir} | wc -l")

#-4)--------------------------------------------------------------------------------------------------------------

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

    df_blast_tmp = df_blast_tmp[df_blast_tmp['pident'] > 90]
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

# Open orfs-dir, look for file, that isnt query_genes_file and ends with .faa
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








