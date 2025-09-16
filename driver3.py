import os

# extension of genome files
genome_ext = ".fna"
protein_ext = ".faa"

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


