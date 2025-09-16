# Concatenate all compiled gene and protein files into a single file
# For gene files:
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
