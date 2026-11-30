def GetReverseComplement(str):
    if str == 'NA':
        return 
    if str == '-':
        return '-'
    dict = {}
    dict['A'] = 'T'
    dict['C'] = 'G'
    dict['G'] = 'C'
    dict['T'] = 'A'
    dict['-'] = '-'
    dict['*'] = '*'
    dict['N'] = 'N'
    str2 = ''
    for i in range(0, len(str)):
        str2 = str2 + dict[str[i]]
    return str2[::-1]

def GetChromosomeNumber(str):
    dict = {'chrI':1, 'chrII':2, 'chrIII':3, 'chrIV':4, 'chrV':5, 'chrVI':6, 'chrVII':7, 'chrVIII':8,
            'chrIX':9, 'chrX':10, 'chrXI':11, 'chrXII':12, 'chrXIII':13, 'chrXIV':14, 'chrXV':15, 'chrXVI':16}
    num = dict[str]
    return num


def GetSequence(file):
    f1 = open(file)
    sequence1 = f1.read()
    sequence1 = str(sequence1.strip().upper())
    sequence1 = ''.join(sequence1.split('\n'))
    return sequence1


sequences = []
sequence1 = GetSequence('chr1.txt')
sequences.append(sequence1)
sequence2 = GetSequence('chr2.txt')
sequences.append(sequence2)
sequence3 = GetSequence('chr3.txt')
sequences.append(sequence3)
sequence4 = GetSequence('chr4.txt')
sequences.append(sequence4)
sequence5 = GetSequence('chr5.txt')
sequences.append(sequence5)
sequence6 = GetSequence('chr6.txt')
sequences.append(sequence6)
sequence7 = GetSequence('chr7.txt')
sequences.append(sequence7)
sequence8 = GetSequence('chr8.txt')
sequences.append(sequence8)
sequence9 = GetSequence('chr9.txt')
sequences.append(sequence9)
sequence10 = GetSequence('chr10.txt')
sequences.append(sequence10)
sequence11 = GetSequence('chr11.txt')
sequences.append(sequence11)
sequence12 = GetSequence('chr12.txt')
sequences.append(sequence12)
sequence13 = GetSequence('chr13.txt')
sequences.append(sequence13)
sequence14 = GetSequence('chr14.txt')
sequences.append(sequence14)
sequence15 = GetSequence('chr15.txt')
sequences.append(sequence15)
sequence16 = GetSequence('chr16.txt')
sequences.append(sequence16)



def CheckOverlap(region, chromosome, position2):
    overlaps = {}
    regions = {}
    for re in region:
        regions[re[3]] = []
    for r in region:
        for a in range(0, len(position2)):
            
            region_start = r[1]
            region_end = r[2]
            if GetChromosomeNumber(r[0]) == chromosome[a]:
                if int(position2[a]) <= (int(region_end)):
                    if int(position2[a]) >= (int(region_start)):
                        overlaps[a] = (chromosome[a], position2[a])
                        regions[r[3]].append((chromosome[a], position2[a]))
                    
          
    return overlaps, regions




def GetDistances(region, chromosome, plus_chromosome, position, plus_position, counts, plus_counts, file):
        #while bin_number <= max(telomere_distances.values()) + 20000:
            #telomere_bins[bin_number] = 0
            #bin_number = bin_number + 20000
    
    distances = {}
    for a in range(0, len(position)):
            for r in region:
                
                region_start = r[1]
                region_end = r[2]
                if GetChromosomeNumber(r[0]) == chromosome[a]:
                    if int(position[a]) <= (int(region_end)):
                        if int(position[a]) >= (int(region_start)):
                            distances[(chromosome[a], position[a], counts[a])] = int(position[a]) - int(region_start)

                            break
    for b in range(0, len(plus_position)): 
        for r in region:
            region_start = r[1]
            region_end = r[2]
            if GetChromosomeNumber(r[0]) == plus_chromosome[b]:                   
                    if int(plus_position[b]) <= (int(region_end)):
                        if int(plus_position[b]) >= (int(region_start)):
                            distances[(plus_chromosome[b], plus_position[b], plus_counts[b])] = int(plus_position[b]) - int(region_start)
                            break
                      
    for d in distances:
        file.write(str(distances[d]))
        file.write('\n')
    return distances

def DistanceDict(distances):
    distance_bins = {10:{}, 20:{}, 30:{}, 40:{}, 50:{}, 60:{}, 70:{}, 80:{}, 90:{}, 100:{}, 110:{}, 120:{}, 130:{}, 140:{}}
    for k in distances.keys():
        for key in distance_bins.keys():
            if distances[k] >= (key - 10) and distances[k] < key:
                if k in distance_bins[key].keys():
                    distance_bins[key][k].append(distances[k])
                else:
                    distance_bins[key][k] = distances[k]
                break
    return distance_bins



def SequenceCounts(chr, pos1, pos2, gene_coor,  gene_strand):
    TS_base = 0
    NTS_base = 0
    previous_plus = []
    previous_minus = []
    gene_counts = {}
    tRNA_TrinucCounts = {0:{}, 1:{}, 2:{}, 3:{}}
    tRNA_total_TrinucCounts = {}

    for x in range (0, len(chr)):
        NTS_gene = 0
        TS_gene = 0
        sequence = sequences[chr[x] - 1]
        

        for i in range(pos1[x] - 1, pos2[x]):
            
            if gene_strand[x] == '+':
                if sequence[i] == 'T' or sequence[i] == 'C':
                    if (chr[x], i) not in previous_plus:
                        NTS_base = NTS_base + 1
                        NTS_gene = NTS_gene + 1
                        seq = sequence[i - 1:i + 2]
                        if seq not in tRNA_TrinucCounts[0].keys():
                            tRNA_TrinucCounts[0][seq] = 1
                        else:
                            tRNA_TrinucCounts[0][seq] = tRNA_TrinucCounts[0][seq] + 1
                        previous_plus.append( (chr[x], i))
                if sequence[i] == 'A' or sequence[i] == 'G':
                    if (chr[x], i) not in previous_plus:
                        TS_base = TS_base + 1
                        TS_gene = TS_gene + 1
                        seq = GetReverseComplement(sequence[i-1:i+2])
                        if seq not in tRNA_TrinucCounts[1].keys():
                            tRNA_TrinucCounts[1][seq] = 1
                        else:
                            tRNA_TrinucCounts[1][seq] = tRNA_TrinucCounts[1][seq] + 1
                        previous_plus.append( (chr[x], i))
            if gene_strand[x] == '-':
                if sequence[i] == 'A' or sequence[i] == 'G':
                    if (chr[x], i) not in previous_minus:
                        NTS_base = NTS_base + 1
                        NTS_gene = NTS_gene + 1
                        seq = GetReverseComplement(sequence[i-1:i+2])
                        if seq not in tRNA_TrinucCounts[0].keys():
                            tRNA_TrinucCounts[0][seq] = 1
                        else:
                            tRNA_TrinucCounts[0][seq] = tRNA_TrinucCounts[0][seq] + 1
                        previous_minus.append( (chr[x], i))
                if sequence[i] == 'T' or sequence[i] == 'C':
                    if (chr[x], i) not in previous_minus:
                        TS_base = TS_base + 1
                        TS_gene = TS_gene + 1
                        seq = sequence[i-1:i+2]
                        if seq not in tRNA_TrinucCounts[1].keys():
                            tRNA_TrinucCounts[1][seq] = 1
                        else:
                            tRNA_TrinucCounts[1][seq] = tRNA_TrinucCounts[1][seq] + 1
                        previous_minus.append( (chr[x], i))
        gene_counts[gene_coor[x]] = (NTS_gene, TS_gene)
            
    NTS_sum = 0
    TS_sum = 0
    for key in tRNA_TrinucCounts[0]:
        NTS_sum = NTS_sum + tRNA_TrinucCounts[0][key]
    for key in tRNA_TrinucCounts[1]:
        TS_sum = TS_sum + tRNA_TrinucCounts[1][key]

    for key in tRNA_TrinucCounts[0]:
        tRNA_total_TrinucCounts[key] = tRNA_TrinucCounts[0][key] + tRNA_TrinucCounts[1][key]
    return tRNA_TrinucCounts, tRNA_total_TrinucCounts

def FindAsymmetry(file, chromosome, position, strand, chr, pos1, pos2, strand_data):

    isolates_asymmetry = {}
    intergenic = []
    intergenic_count = 0
    NTS = []
    NTS_count = 0
    C_NTS = 0
    T_NTS = 0
    TS = []
    C_TS = 0
    T_TS = 0
    TS_count = 0
    NTS_sequence_contexts = {}
    TS_sequence_contexts = {}

    po = 0
    p2 = 1
    #Goes through mutation positions and gene positions in parallel to check whether a mutation is in a gene
    while po <= (len(position) - 1)  and p2 <= len(pos2): 
            if position[po] >= pos1[p2 - 1] and position[po] <= pos2[p2 -1] and chromosome[po] == chr[p2 - 1]:
            #falls within gene 
            #The template will be in the opposite orientation as the transcript.
                if strand[po] == strand_data[p2 - 1]:
                    NTS.append([chromosome[po], position[po], strand[po]])
                    NTS_count = NTS_count + 1

        
                else:
                    TS.append([chromosome[po], position[po],  strand[po]])
                    TS_count = TS_count + 1
                    

                
                file.write(str(chromosome[po]) + '\t' + str(position[po]) + '\t' + strand[po])
                file.write('\n')
                po = po + 1
        #Falls between genes
            elif p2 < len(pos1) and position[po] > pos2[p2 - 1] and position[po] < pos1[p2] and chromosome[po] == chr[p2 - 1]:
                intergenic.append([chromosome[po], position[po],  strand[po]])
                intergenic_count = intergenic_count + 1
                po = po + 1

            elif chromosome[po] == 5 and  chr[p2 - 1] == 9:
                p2 = p2 + 1

            elif chromosome[po] == 9 and  chr[p2 - 1] == 5:
                intergenic.append([chromosome[po], position[po], strand[po]])
                intergenic_count = intergenic_count + 1
                po = po + 1

            elif chromosome[po] < chr[p2 - 1]:
                intergenic.append([chromosome[po], position[po], strand[po]])
                intergenic_count = intergenic_count + 1
                po = po + 1

            #Move on to the next chromosome    
            elif chromosome[po] > chr[p2 - 1]:
                p2 = p2 + 1
        #Mutation position is greater than the end position of the current gene, so we move on to the next one.
            elif position[po] > pos2[p2 - 1] :
                p2 = p2 + 1

            elif position[po] < pos2[p2-1]:
                intergenic.append([chromosome[po], position[po],  strand[po]])
                intergenic_count = intergenic_count + 1
                po = po + 1
    return NTS_count, TS_count, NTS_sequence_contexts, TS_sequence_contexts, NTS, TS

def ReadWigFile(filename):
    position_list = []
    chromosome = []
    position = []
    count = []
    check_mit = False
    chrom_count = 0
    f = open(filename)
    data = f.read()
    lines = [s.strip().split() for s in data.splitlines()]
    for line in lines:
        if 'M' in line[1]:
            check_mit = True

        elif 'v' not in line[0] and check_mit == False:
            chromosome.append(chrom_count)
            position.append(int(line[0]))
            position_list.append((chrom_count, int(line[0])))
            count.append(line[1])
        elif 'v' in line[0]:
            check_mit = False
            chrom_count = int(GetChromosomeNumber(line[1][6:]))
        
    return position, count, chromosome, position_list

def GetGeneStrand(chromosome, position):
    strand = []
    for p in range(0, len(position)):
        sequence = sequences[chromosome[p] - 1]
        print(len(sequence))
        print(position[p])
        if sequence[position[p] - 1] == 'C' or sequence[position[p] - 1] == 'T':
            strand.append('+')
        else:
            strand.append('-')
    return strand



def FindNumberRepaired(chromosome, position, count1, count2, file):
    repair_count = {}
    total_count = {}
    for p in range(0, len(position)):
        repair_count[(chromosome[p],position[p])] = float(count2[p]) - float(count1[p])
        total_count[(chromosome[p],position[p])] = float(count2[p])
    for r in repair_count.keys():
        file.write(str(repair_count[r]))
        file.write('\n')

    return repair_count, total_count

def FindFractionRepaired(chromosome, position, count1, count2, file):
    repair_fraction = {}
    for p in range(0, len(position)):
        if float(count2[p]) != 0:
            repair_fraction[(chromosome[p],position[p])] = (float(count2[p]) - float(count1[p]))/float(count2[p])
        else:
            repair_fraction[(chromosome[p],position[p])] = 0
        for r in repair_fraction.keys():
            file.write(str(repair_fraction[r]))
            file.write('\n')
    return repair_fraction




def FindTotalFractionRepaired(chromosome, position, repair_count, repair_count_plus, count2, count2_plus):
    total_sum = 0
    repair_sum = 0
    for p in range(0, len(count2)):
        total_sum += float(count2[p])
        #repair_sum += float(repair_count[(chromosome[p], position[p])])
        repair_sum += float(repair_count[p])
    for q in range(0, len(count2_plus)):
        total_sum += float(count2_plus[q])
            #repair_sum += float(repair_count[(chromosome[p], position[p])])
        repair_sum += float(repair_count_plus[q])
    print(total_sum)
    repair_fraction = int(repair_sum)/int(total_sum)
    return repair_fraction


def GetData2(file, gene):
    strain_chr = []
    strain_pos1 = []
    strain_pos2 = []
    strain_trinucleotide = []
    strain_mutation = []
    strain_strand = []
    strain_data = file.read()
    strain_lines = [s.strip().split() for s in strain_data.splitlines()]
    for line in strain_lines:
        if line[7] == gene:
            strain_chr.append(line[0])
            strain_pos1.append(int(line[1]))
            strain_pos2.append(int(line[2]))
            strain_trinucleotide.append(line[3])
            strain_mutation.append(line[4])
            strain_strand.append(line[5])
    return strain_chr, strain_pos1, strain_pos2, strain_trinucleotide, strain_mutation, strain_strand


with open('SgdOther.txt') as g:
    gene_data = g.read()
lines2 = [s.strip().split() for s in gene_data.splitlines()]
coordinates = []
gene_strand = []
coordinates2 = []
gene_strand2 = []

for line in lines2:
    #for i in range(0, len(line)):
        #if 'tRNA' in line[i]:
    if line[1] != 'chrM':
        if line[4][0] == 't':
                coordinates.append((line[1], line[2], line[3], line[4]))
                gene_strand.append(line[6])
                coordinates2.append((line[1], line[2], line[3], line[4]))
                gene_strand2.append(line[6])
        for j in range(0, len(line)):
            if "(snoRNA)" in line[j] or "U6 snRNA" in line[j]:# or "(5S rRNA)" in line[j]:
                coordinates2.append((line[1], line[2], line[3], line[4]))
                gene_strand2.append(line[6]) 


chr = []
pos1 = []
pos2 = []
gene_coor = []
gene_name = []

for c in coordinates:
    chr.append(GetChromosomeNumber(c[0]))
    pos1.append(int(c[1]))
    pos2.append(int(c[2]))
    gene_coor.append(c[3])
    gene_name.append(c[3])

chr2 = []
pos1_2 = []
pos2_2 = []
gene_coor2 = []
gene_name2 = []

for c in coordinates2:
    chr2.append(GetChromosomeNumber(c[0]))
    pos1_2.append(int(c[1]))
    pos2_2.append(int(c[2]))
    gene_coor2.append(c[3])
    gene_name2.append(c[3])


data_2hr = ReadWigFile("mvr1-2h_R1_dipy_bk_minus.wig")
position_2hr = data_2hr[0]
counts_2hr = data_2hr[1]
chromosome_2hr = data_2hr[2]

data_0hr = ReadWigFile("mvr1-0h_R1_dipy_bk_minus.wig")
position_0hr = data_0hr[0]
counts_0hr = data_0hr[1]
chromosome_0hr = data_0hr[2]

strand_2hr = GetGeneStrand(chromosome_2hr, position_2hr)
strand_0hr = GetGeneStrand(chromosome_0hr, position_0hr)

data_2hr_plus = ReadWigFile("mvr1-2h_R1_dipy_bk_plus 1.wig")
position_2hr_plus = data_2hr_plus[0]
counts_2hr_plus = data_2hr_plus[1]
chromosome_2hr_plus = data_2hr_plus[2]

data_0hr_plus = ReadWigFile("mvr1-0h_R1_dipy_bk_plus.wig")
position_0hr_plus = data_0hr_plus[0]
counts_0hr_plus = data_0hr_plus[1]
chromosome_0hr_plus = data_0hr_plus[2]


strand_2hr_plus = GetGeneStrand(chromosome_2hr_plus, position_2hr_plus)
strand_0hr_plus = GetGeneStrand(chromosome_0hr_plus, position_0hr_plus)




data_2hr_no2 = ReadWigFile("mvr8-2h_R1_dipysorted_minusstrand.wig")
position_2hr_no2 = data_2hr_no2[0]
counts_2hr_no2 = data_2hr_no2[1]
chromosome_2hr_no2 = data_2hr_no2[2]
position_list = data_2hr_no2[3]


data_0hr_no2 = ReadWigFile("mvr8-0h_R1_dipysorted_minusstrand.wig")
# unfiltered_position_0hr_no2 = data_0hr_no2[0]
# unfiltered_counts_0hr_no2 = data_0hr_no2[1]
# unfiltered_chromosome_0hr_no2 = data_0hr_no2[2]

position_0hr_no2 = data_0hr_no2[0]
counts_0hr_no2 = data_0hr_no2[1]
chromosome_0hr_no2 = data_0hr_no2[2]


position_0hr_no2 = []
counts_0hr_no2 = []
chromosome_0hr_no2 = []

# for x in range(0, len(unfiltered_position_0hr_no2)):
#     if (unfiltered_chromosome_0hr_no2[x],unfiltered_position_0hr_no2[x]) in position_list:
#         position_0hr_no2.append(unfiltered_position_0hr_no2[x])
#         chromosome_0hr_no2.append(unfiltered_chromosome_0hr_no2[x])
#         counts_0hr_no2.append(unfiltered_counts_0hr_no2[x])


strand_2hr_no2 = GetGeneStrand(chromosome_2hr_no2, position_2hr_no2)
strand_0hr_no2 = GetGeneStrand(chromosome_0hr_no2, position_0hr_no2)

data_2hr_plus_no2 = ReadWigFile("mvr8-2h_R1_dipysorted_plusstrand.wig")
position_2hr_plus_no2 = data_2hr_plus_no2[0]
counts_2hr_plus_no2 = data_2hr_plus_no2[1]
chromosome_2hr_plus_no2 = data_2hr_plus_no2[2]



data_0hr_plus_no2 = ReadWigFile("mvr8-0h_R1_dipysorted_plusstrand.wig")
# unfiltered_position_0hr_plus_no2 = data_0hr_plus_no2[0]
# unfiltered_counts_0hr_plus_no2 = data_0hr_plus_no2[1]
# unfiltered_chromosome_0hr_plus_no2 = data_0hr_plus_no2[2]
# position_list2 = data_0hr_plus_no2[3]

position_0hr_plus_no2 = data_0hr_plus_no2[0]
counts_0hr_plus_no2 = data_0hr_plus_no2[1]
chromosome_0hr_plus_no2 = data_0hr_plus_no2[2]
position_list2 = data_0hr_plus_no2[3]


position_0hr_plus_no2 = []
counts_0hr_plus_no2 = []
chromosome_0hr_plus_no2 = []

# for x in range(0, len(unfiltered_position_0hr_plus_no2)):
#     if (unfiltered_chromosome_0hr_plus_no2[x],unfiltered_position_0hr_plus_no2[x]) in position_list2:
#         position_0hr_plus_no2.append(unfiltered_position_0hr_plus_no2[x])
#         chromosome_0hr_plus_no2.append(unfiltered_chromosome_0hr_plus_no2[x])
#         counts_0hr_plus_no2.append(unfiltered_counts_0hr_plus_no2[x])



strand_2hr_plus_no2 = GetGeneStrand(chromosome_2hr_plus_no2, position_2hr_plus_no2)
strand_0hr_plus_no2 = GetGeneStrand(chromosome_0hr_plus_no2, position_0hr_plus_no2)



#Separate tRNA and nontRNA CPDs
def FindtRNA(chromosome, position, count, strand, coordinates):
    new_chromosome = []
    new_position = []
    new_count = []
    new_strand = []
    genes = []
    gene_ids = []

    new_chromosome_nol = []
    new_position_nol = []
    new_position1_nol = []
    new_count_nol = []
    new_strand_nol = []


    results = CheckOverlap(coordinates, chromosome, position)
    overlaps = results[0]
    regions = results[1]
    counts = 0
    for p in range(0, len(position)):

        if (chromosome[p], position[p]) in overlaps.values():
            new_chromosome.append(chromosome[p])
            new_position.append(position[p])
            new_count.append(count[p])
            new_strand.append(strand[p])
            value = False
            for key in regions.keys():
                if (chromosome[p], position[p]) in regions[key]:
                    genes.append(key)
                    value = True
                if key not in gene_ids:
                    gene_ids.append(key)
                    #break
                
            if value == False:
                print("error")
        else:
                new_chromosome_nol.append(chromosome[p])
                new_position_nol.append(position[p])
                new_strand_nol.append(strand[p])
                new_count_nol.append(count[p])
    return new_chromosome, new_position, new_strand, new_count, genes, gene_ids, new_chromosome_nol, new_position_nol, new_strand_nol, new_count_nol


tdata_0hr = FindtRNA(chromosome_0hr, position_0hr, counts_0hr, strand_0hr, coordinates)
tdata_0hr2 = FindtRNA(chromosome_0hr, position_0hr, counts_0hr, strand_0hr, coordinates2)
tdata_2hr = FindtRNA(chromosome_2hr, position_2hr, counts_2hr, strand_2hr, coordinates)
tdata_2hr2 = FindtRNA(chromosome_2hr, position_2hr, counts_2hr, strand_2hr, coordinates2)

tdata_0hr_plus = FindtRNA(chromosome_0hr_plus, position_0hr_plus, counts_0hr_plus, strand_0hr_plus, coordinates)
tdata_2hr_plus = FindtRNA(chromosome_2hr_plus, position_2hr_plus, counts_2hr_plus, strand_2hr_plus, coordinates)

tdata_0hr_no2 = FindtRNA(chromosome_0hr_no2, position_0hr_no2, counts_0hr_no2, strand_0hr_no2, coordinates)
tdata_2hr_no2 = FindtRNA(chromosome_2hr_no2, position_2hr_no2, counts_2hr_no2, strand_2hr_no2, coordinates)

tdata_0hr_plus_no2 = FindtRNA(chromosome_0hr_plus_no2, position_0hr_plus_no2, counts_0hr_plus_no2, strand_0hr_plus_no2, coordinates)
tdata_2hr_plus_no2 = FindtRNA(chromosome_2hr_plus_no2, position_2hr_plus_no2, counts_2hr_plus_no2, strand_2hr_plus_no2, coordinates)

new_chromosome_0hr = tdata_0hr[0]
new_position_0hr = tdata_0hr[1]
new_strand_0hr = tdata_0hr[2]
new_counts_0hr = tdata_0hr[3]
genes_0hr = tdata_0hr[4]
gene_ids_0hr = tdata_0hr[5]
new_chromosome_0hr_nol = tdata_0hr[6]
new_position_0hr_nol = tdata_0hr[7]
new_strand_0hr_nol = tdata_0hr[8]
new_counts_0hr_nol = tdata_0hr[9]

count = 0
for a in range(0, len(new_counts_0hr)):
    count += float(new_counts_0hr[a])


new_chromosome_0hr2 = tdata_0hr2[0]
new_position_0hr2 = tdata_0hr2[1]
new_strand_0hr2 = tdata_0hr2[2]
new_counts_0hr2 = tdata_0hr2[3]
genes_0hr2 = tdata_0hr2[4]
gene_ids_0hr2 = tdata_0hr2[5]
new_chromosome_0hr_nol2 = tdata_0hr2[6]
new_position_0hr_nol2 = tdata_0hr2[7]
new_strand_0hr_nol2 = tdata_0hr2[8]
new_counts_0hr_nol2 = tdata_0hr2[9]

new_chromosome_2hr = tdata_2hr[0]
new_position_2hr = tdata_2hr[1]
new_strand_2hr = tdata_2hr[2]
new_counts_2hr = tdata_2hr[3]
genes_2hr = tdata_2hr[4]
gene_ids_2hr = tdata_2hr[5]
new_chromosome_2hr_nol = tdata_2hr[6]
new_position_2hr_nol = tdata_2hr[7]
new_strand_2hr_nol = tdata_2hr[8]
new_counts_2hr_nol = tdata_2hr[9]

new_chromosome_2hr2 = tdata_2hr2[0]
new_position_2hr2 = tdata_2hr2[1]
new_strand_2hr2 = tdata_2hr2[2]
new_counts_2hr2 = tdata_2hr2[3]
genes_2hr2 = tdata_2hr2[4]
gene_ids_2hr2 = tdata_2hr2[5]
new_chromosome_2hr_nol2 = tdata_2hr2[6]
new_position_2hr_nol2 = tdata_2hr2[7]
new_strand_2hr_nol2 = tdata_2hr2[8]
new_counts_2hr_nol2 = tdata_2hr2[9]


new_chromosome_0hr_plus = tdata_0hr_plus[0]
new_position_0hr_plus = tdata_0hr_plus[1]
new_strand_0hr_plus = tdata_0hr_plus[2]
new_counts_0hr_plus = tdata_0hr_plus[3]
genes_0hr_plus = tdata_0hr_plus[4]
gene_ids_0hr_plus = tdata_0hr_plus[5]
new_chromosome_0hr_nol_plus = tdata_0hr_plus[6]
new_position_0hr_nol_plus = tdata_0hr_plus[7]
new_strand_0hr_nol_plus = tdata_0hr_plus[8]
new_counts_0hr_nol_plus = tdata_0hr_plus[9]

count = 0
for a in range(0, len(new_counts_0hr_plus)):
    count += float(new_counts_0hr_plus[a])

new_chromosome_2hr_plus = tdata_2hr_plus[0]
new_position_2hr_plus = tdata_2hr_plus[1]
new_strand_2hr_plus = tdata_2hr_plus[2]
new_counts_2hr_plus = tdata_2hr_plus[3]
genes_2hr_plus = tdata_2hr_plus[4]
gene_ids_2hr_plus = tdata_2hr_plus[5]
new_chromosome_2hr_nol_plus = tdata_2hr_plus[6]
new_position_2hr_nol_plus = tdata_2hr_plus[7]
new_strand_2hr_nol_plus = tdata_2hr_plus[8]
new_counts_2hr_nol_plus = tdata_2hr_plus[9]

new_chromosome_0hr_no2 = tdata_0hr_no2[0]
new_position_0hr_no2 = tdata_0hr_no2[1]
new_strand_0hr_no2 = tdata_0hr_no2[2]
new_counts_0hr_no2 = tdata_0hr_no2[3]
genes_0hr_no2 = tdata_0hr_no2[4]
gene_ids_0hr_no2 = tdata_0hr_no2[5]
new_chromosome_0hr_nol_no2 = tdata_0hr_no2[6]
new_position_0hr_nol_no2 = tdata_0hr_no2[7]
new_strand_0hr_nol_no2 = tdata_0hr_no2[8]
new_counts_0hr_nol_no2 = tdata_0hr_no2[9]

new_chromosome_2hr_no2 = tdata_2hr_no2[0]
new_position_2hr_no2 = tdata_2hr_no2[1]
new_strand_2hr_no2 = tdata_2hr_no2[2]
new_counts_2hr_no2 = tdata_2hr_no2[3]
genes_2hr_no2 = tdata_2hr_no2[4]
gene_ids_2hr_no2 = tdata_2hr_no2[5]
new_chromosome_2hr_nol_no2 = tdata_2hr_no2[6]
new_position_2hr_nol_no2 = tdata_2hr_no2[7]
new_strand_2hr_nol_no2 = tdata_2hr_no2[8]
new_counts_2hr_nol_no2 = tdata_2hr_no2[9]

new_chromosome_0hr_plus_no2 = tdata_0hr_plus_no2[0]
new_position_0hr_plus_no2 = tdata_0hr_plus_no2[1]
new_strand_0hr_plus_no2 = tdata_0hr_plus_no2[2]
new_counts_0hr_plus_no2 = tdata_0hr_plus_no2[3]
genes_0hr_plus_no2 = tdata_0hr_plus_no2[4]
gene_ids_0hr_plus_no2 = tdata_0hr_plus_no2[5]
new_chromosome_0hr_nol_plus_no2 = tdata_0hr_plus_no2[6]
new_position_0hr_nol_plus_no2 = tdata_0hr_plus_no2[7]
new_strand_0hr_nol_plus_no2 = tdata_0hr_plus_no2[8]
new_counts_0hr_nol_plus_no2 = tdata_0hr_plus_no2[9]

new_chromosome_2hr_plus_no2 = tdata_2hr_plus_no2[0]
new_position_2hr_plus_no2 = tdata_2hr_plus_no2[1]
new_strand_2hr_plus_no2 = tdata_2hr_plus_no2[2]
new_counts_2hr_plus_no2 = tdata_2hr_plus_no2[3]
genes_2hr_plus_no2 = tdata_2hr_plus_no2[4]
gene_ids_2hr_plus_no2 = tdata_2hr_plus_no2[5]
new_chromosome_2hr_nol_plus_no2 = tdata_2hr_plus_no2[6]
new_position_2hr_nol_plus_no2 = tdata_2hr_plus_no2[7]
new_strand_2hr_nol_plus_no2 = tdata_2hr_plus_no2[8]
new_counts_2hr_nol_plus_no2 = tdata_2hr_plus_no2[9]


file1 = open("2hr_strandasymmetry_tRNA", 'w+')
file2 = open("0hr_strandasymmetry_tRNA", 'w+')
file3 = open("2hr_strandasymmetry_allpol3", 'w+')
file4 = open("0hr_strandasymmetry_allpol3", 'w+')

data1 = FindAsymmetry(file1, new_chromosome_2hr, new_position_2hr, new_strand_2hr, chr, pos1, pos2, gene_strand)
data2 = FindAsymmetry(file2, new_chromosome_0hr, new_position_0hr, new_strand_0hr, chr, pos1, pos2, gene_strand)
data3 = FindAsymmetry(file3, new_chromosome_2hr, new_position_2hr, new_strand_2hr, chr2, pos1_2, pos2_2, gene_strand2)
data4 = FindAsymmetry(file4, new_chromosome_0hr, new_position_0hr, new_strand_0hr, chr2, pos1_2, pos2_2, gene_strand2)

file1.close()
file2.close()
file3.close()
file4.close()

file5 = open("2hr_strandasymmetry_tRNA_plus", 'w+')
file6 = open("0hr_strandasymmetry_tRNA_plus", 'w+')

data5 = FindAsymmetry(file5, new_chromosome_2hr_plus, new_position_2hr_plus, new_strand_2hr_plus, chr, pos1, pos2, gene_strand)
data6 = FindAsymmetry(file6, new_chromosome_0hr_plus, new_position_0hr_plus, new_strand_0hr_plus, chr, pos1, pos2, gene_strand)

file5.close()
file6.close()


file7 = open("2hr_strandasymmetry_tRNA_nopol2", 'w+')
file8 = open("0hr_strandasymmetry_tRNA_nopol2", 'w+')

data7 = FindAsymmetry(file7, new_chromosome_2hr_no2, new_position_2hr_no2, new_strand_2hr_no2, chr, pos1, pos2, gene_strand)
data8 = FindAsymmetry(file8, new_chromosome_0hr_no2, new_position_0hr_no2, new_strand_0hr_no2, chr, pos1, pos2, gene_strand)

file7.close()
file8.close()

file9 = open("2hr_strandasymmetry_tRNA_plus_nopol2", 'w+')
file10 = open("0hr_strandasymmetry_tRNA_plus_nopol2", 'w+')

data9 = FindAsymmetry(file9, new_chromosome_2hr_plus_no2, new_position_2hr_plus_no2, new_strand_2hr_plus_no2, chr, pos1, pos2, gene_strand)
data10 = FindAsymmetry(file10, new_chromosome_0hr_plus_no2, new_position_0hr_plus_no2, new_strand_0hr_plus_no2, chr, pos1, pos2, gene_strand)

file9.close()
file10.close()

NTS_2hr = data1[4]
TS_2hr = data1[5]

NTS_0hr = data2[4]
TS_0hr = data2[5]

NTS_2hr2 = data3[4]
TS_2hr2 = data3[5]

NTS_0hr2 = data4[4]
TS_0hr2 = data4[5]

NTS_chromosome_2hr = []
NTS_position_2hr = []
NTS_counts_2hr = []
NTS_genes_2hr = []
for x in range(0, len(new_chromosome_2hr)):
    if [new_chromosome_2hr[x], new_position_2hr[x],  new_strand_2hr[x]] in NTS_2hr:
        NTS_chromosome_2hr.append(new_chromosome_2hr[x])
        NTS_position_2hr.append(new_position_2hr[x])
        NTS_counts_2hr.append(new_counts_2hr[x])
        NTS_genes_2hr.append(genes_2hr[x])

TS_chromosome_2hr = []
TS_position_2hr = []
TS_counts_2hr = []
TS_genes_2hr = []
for x in range(0, len(new_chromosome_2hr)):
    if [new_chromosome_2hr[x], new_position_2hr[x],  new_strand_2hr[x]] in TS_2hr:
        TS_chromosome_2hr.append(new_chromosome_2hr[x])
        TS_position_2hr.append(new_position_2hr[x])
        TS_counts_2hr.append(new_counts_2hr[x])
        TS_genes_2hr.append(genes_2hr[x])


NTS_chromosome_0hr = []
NTS_position_0hr = []
NTS_counts_0hr = []
NTS_genes_0hr = []
for x in range(0, len(new_chromosome_0hr)):
    if [new_chromosome_0hr[x], new_position_0hr[x],  new_strand_0hr[x]] in NTS_0hr:
        NTS_chromosome_0hr.append(new_chromosome_0hr[x])
        NTS_position_0hr.append(new_position_0hr[x])
        NTS_counts_0hr.append(new_counts_0hr[x])
        NTS_genes_0hr.append(genes_0hr[x])

NTS_0hr_counts = 0
for c in range(0, len(NTS_counts_0hr)):
    NTS_0hr_counts = NTS_0hr_counts + float(NTS_counts_0hr[c])



TS_chromosome_0hr = []
TS_position_0hr = []
TS_counts_0hr = [] 
TS_genes_0hr = []
for x in range(0, len(new_chromosome_0hr)):
    if [new_chromosome_0hr[x], new_position_0hr[x],  new_strand_0hr[x]] in TS_2hr:
        TS_chromosome_0hr.append(new_chromosome_0hr[x])
        TS_position_0hr.append(new_position_0hr[x])
        TS_counts_0hr.append(new_counts_0hr[x])
        TS_genes_0hr.append(genes_0hr[x])

TS_0hr_counts = 0
for c in range(0, len(TS_counts_0hr)):
    TS_0hr_counts = TS_0hr_counts + float(TS_counts_0hr[c])


NTS_2hr_plus = data5[4]
TS_2hr_plus = data5[5]

NTS_0hr_plus = data6[4]
TS_0hr_plus = data6[5]

NTS_chromosome_2hr_plus = []
NTS_position_2hr_plus = []
NTS_counts_2hr_plus = []
NTS_genes_2hr_plus = []
for x in range(0, len(new_chromosome_2hr_plus)):
    if [new_chromosome_2hr_plus[x], new_position_2hr_plus[x],  new_strand_2hr_plus[x]] in NTS_2hr_plus:
        NTS_chromosome_2hr_plus.append(new_chromosome_2hr_plus[x])
        NTS_position_2hr_plus.append(new_position_2hr_plus[x])
        NTS_counts_2hr_plus.append(new_counts_2hr_plus[x])
        NTS_genes_2hr_plus.append(genes_2hr_plus[x])

TS_chromosome_2hr_plus = []
TS_position_2hr_plus = []
TS_counts_2hr_plus = []
TS_genes_2hr_plus = []
for x in range(0, len(new_chromosome_2hr_plus)):
    if [new_chromosome_2hr_plus[x], new_position_2hr_plus[x],  new_strand_2hr_plus[x]] in TS_2hr_plus:
        TS_chromosome_2hr_plus.append(new_chromosome_2hr_plus[x])
        TS_position_2hr_plus.append(new_position_2hr_plus[x])
        TS_counts_2hr_plus.append(new_counts_2hr_plus[x])
        TS_genes_2hr_plus.append(genes_2hr_plus[x])

NTS_chromosome_0hr_plus = []
NTS_position_0hr_plus = []
NTS_counts_0hr_plus = []
NTS_genes_0hr_plus = []
for x in range(0, len(new_chromosome_0hr_plus)):
    if [new_chromosome_0hr_plus[x], new_position_0hr_plus[x],  new_strand_0hr_plus[x]] in NTS_0hr_plus:
        NTS_chromosome_0hr_plus.append(new_chromosome_0hr_plus[x])
        NTS_position_0hr_plus.append(new_position_0hr_plus[x])
        NTS_counts_0hr_plus.append(new_counts_0hr_plus[x])
        NTS_genes_0hr_plus.append(genes_0hr_plus[x])

NTS_0hr_counts_plus = 0
for c in range(0, len(NTS_counts_0hr_plus)):
    NTS_0hr_counts_plus = NTS_0hr_counts_plus + float(NTS_counts_0hr_plus[c])


TS_chromosome_0hr_plus = []
TS_position_0hr_plus = []
TS_counts_0hr_plus = [] 
TS_genes_0hr_plus = []
for x in range(0, len(new_chromosome_0hr_plus)):
    if [new_chromosome_0hr_plus[x], new_position_0hr_plus[x],  new_strand_0hr_plus[x]] in TS_2hr_plus:
        TS_chromosome_0hr_plus.append(new_chromosome_0hr_plus[x])
        TS_position_0hr_plus.append(new_position_0hr_plus[x])
        TS_counts_0hr_plus.append(new_counts_0hr_plus[x])
        TS_genes_0hr_plus.append(genes_0hr_plus[x])


TS_0hr_counts_plus = 0
for c in range(0, len(TS_counts_0hr_plus)):
    TS_0hr_counts_plus = TS_0hr_counts_plus + float(TS_counts_0hr_plus[c])

NTS_2hr_no2 = data7[4]
TS_2hr_no2 = data7[5]

NTS_0hr_no2 = data8[4]
TS_0hr_no2 = data8[5]

NTS_chromosome_2hr_no2 = []
NTS_position_2hr_no2 = []
NTS_counts_2hr_no2 = []
NTS_genes_2hr_no2 = []
for x in range(0, len(new_chromosome_2hr_no2)):
    if [new_chromosome_2hr_no2[x], new_position_2hr_no2[x],  new_strand_2hr_no2[x]] in NTS_2hr_no2:
        NTS_chromosome_2hr_no2.append(new_chromosome_2hr_no2[x])
        NTS_position_2hr_no2.append(new_position_2hr_no2[x])
        NTS_counts_2hr_no2.append(new_counts_2hr_no2[x])
        NTS_genes_2hr_no2.append(genes_2hr_no2[x])

TS_chromosome_2hr_no2 = []
TS_position_2hr_no2 = []
TS_counts_2hr_no2 = []
TS_genes_2hr_no2 = []
for x in range(0, len(new_chromosome_2hr_no2)):
    if [new_chromosome_2hr_no2[x], new_position_2hr_no2[x],  new_strand_2hr_no2[x]] in TS_2hr_no2:
        TS_chromosome_2hr_no2.append(new_chromosome_2hr_no2[x])
        TS_position_2hr_no2.append(new_position_2hr_no2[x])
        TS_counts_2hr_no2.append(new_counts_2hr_no2[x])
        TS_genes_2hr_no2.append(genes_2hr_no2[x])


NTS_chromosome_0hr_no2 = []
NTS_position_0hr_no2 = []
NTS_counts_0hr_no2 = []
NTS_genes_0hr_no2 = []
for x in range(0, len(new_chromosome_0hr_no2)):
    if [new_chromosome_0hr_no2[x], new_position_0hr_no2[x],  new_strand_0hr_no2[x]] in NTS_0hr_no2:
        NTS_chromosome_0hr_no2.append(new_chromosome_0hr_no2[x])
        NTS_position_0hr_no2.append(new_position_0hr_no2[x])
        NTS_counts_0hr_no2.append(new_counts_0hr_no2[x])
        NTS_genes_0hr_no2.append(genes_0hr_no2[x])

TS_chromosome_0hr_no2 = []
TS_position_0hr_no2 = []
TS_counts_0hr_no2 = [] 
TS_genes_0hr_no2 = []
for x in range(0, len(new_chromosome_0hr_no2)):
    if [new_chromosome_0hr_no2[x], new_position_0hr_no2[x],  new_strand_0hr_no2[x]] in TS_2hr_no2:
        TS_chromosome_0hr_no2.append(new_chromosome_0hr_no2[x])
        TS_position_0hr_no2.append(new_position_0hr_no2[x])
        TS_counts_0hr_no2.append(new_counts_0hr_no2[x])
        TS_genes_0hr_no2.append(genes_0hr_no2[x])


NTS_2hr_plus_no2 = data9[4]
TS_2hr_plus_no2 = data9[5]

NTS_0hr_plus_no2 = data10[4]
TS_0hr_plus_no2 = data10[5]

NTS_chromosome_2hr_plus_no2 = []
NTS_position_2hr_plus_no2 = []
NTS_counts_2hr_plus_no2 = []
NTS_genes_2hr_plus_no2 = []
for x in range(0, len(new_chromosome_2hr_plus_no2)):
    if [new_chromosome_2hr_plus_no2[x], new_position_2hr_plus_no2[x],  new_strand_2hr_plus_no2[x]] in NTS_2hr_plus_no2:
        NTS_chromosome_2hr_plus_no2.append(new_chromosome_2hr_plus_no2[x])
        NTS_position_2hr_plus_no2.append(new_position_2hr_plus_no2[x])
        NTS_counts_2hr_plus_no2.append(new_counts_2hr_plus_no2[x])
        NTS_genes_2hr_plus_no2.append(genes_2hr_plus_no2[x])

TS_chromosome_2hr_plus_no2 = []
TS_position_2hr_plus_no2 = []
TS_counts_2hr_plus_no2 = []
TS_genes_2hr_plus_no2 = []
for x in range(0, len(new_chromosome_2hr_plus_no2)):
    if [new_chromosome_2hr_plus_no2[x], new_position_2hr_plus_no2[x],  new_strand_2hr_plus_no2[x]] in TS_2hr_plus_no2:
        TS_chromosome_2hr_plus_no2.append(new_chromosome_2hr_plus_no2[x])
        TS_position_2hr_plus_no2.append(new_position_2hr_plus_no2[x])
        TS_counts_2hr_plus_no2.append(new_counts_2hr_plus_no2[x])
        TS_genes_2hr_plus_no2.append(genes_2hr_plus_no2[x])

NTS_chromosome_0hr_plus_no2 = []
NTS_position_0hr_plus_no2 = []
NTS_counts_0hr_plus_no2 = []
NTS_genes_0hr_plus_no2 = []
for x in range(0, len(new_chromosome_0hr_plus_no2)):
    if [new_chromosome_0hr_plus_no2[x], new_position_0hr_plus_no2[x],  new_strand_0hr_plus_no2[x]] in NTS_0hr_plus_no2:
        NTS_chromosome_0hr_plus_no2.append(new_chromosome_0hr_plus_no2[x])
        NTS_position_0hr_plus_no2.append(new_position_0hr_plus_no2[x])
        NTS_counts_0hr_plus_no2.append(new_counts_0hr_plus_no2[x])
        NTS_genes_0hr_plus_no2.append(genes_0hr_plus_no2[x])

TS_chromosome_0hr_plus_no2 = []
TS_position_0hr_plus_no2 = []
TS_counts_0hr_plus_no2 = [] 
TS_genes_0hr_plus_no2 = []
for x in range(0, len(new_chromosome_0hr_plus_no2)):
    if [new_chromosome_0hr_plus_no2[x], new_position_0hr_plus_no2[x],  new_strand_0hr_plus_no2[x]] in TS_2hr_plus_no2:
        TS_chromosome_0hr_plus_no2.append(new_chromosome_0hr_plus_no2[x])
        TS_position_0hr_plus_no2.append(new_position_0hr_plus_no2[x])
        TS_counts_0hr_plus_no2.append(new_counts_0hr_plus_no2[x])
        TS_genes_0hr_plus_no2.append(genes_0hr_plus_no2[x])


file11 = open("NTS_repaired", 'w+')
file12 = open("TS_repaired", 'w+')

NTS_result =  FindNumberRepaired(NTS_chromosome_0hr, NTS_position_0hr, NTS_counts_2hr,NTS_counts_0hr, file11)
TS_result = FindNumberRepaired(TS_chromosome_0hr, TS_position_0hr, TS_counts_2hr,TS_counts_0hr, file12)

NTS_repaired = NTS_result[0]
TS_repaired = TS_result[0]

NTS_CPD = NTS_result[1]
TS_CPD = TS_result[1]

file11.close()
file12.close()

file13 = open("NTS_repaired_fraction", 'w+')
file14 = open("TS_repaired_fraction", 'w+')


NTS_fraction_repaired = FindFractionRepaired(NTS_chromosome_0hr, NTS_position_0hr, NTS_counts_2hr,NTS_counts_0hr, file13)
TS_fraction_repaired = FindFractionRepaired(TS_chromosome_0hr, TS_position_0hr, TS_counts_2hr,TS_counts_0hr, file14)

file13.close()
file14.close()

NTS_repaired2 = []
for key in NTS_repaired:
    NTS_repaired2.append(NTS_repaired[key])

TS_repaired2 = []
for key in TS_repaired:
    TS_repaired2.append(TS_repaired[key])

# NTS_totalfraction_repaired = FindTotalFractionRepaired(NTS_chromosome_0hr, NTS_position_0hr,NTS_repaired2, NTS_counts_0hr)
# TS_totalfraction_repaired = FindTotalFractionRepaired(TS_chromosome_0hr, TS_position_0hr,TS_repaired2,TS_counts_0hr)

# print(NTS_totalfraction_repaired)
# print(TS_totalfraction_repaired)


file15 = open("NTS_repaired_plus", 'w+')
file16 = open("TS_repaired_plus", 'w+')

NTS_repaired_plus_result = FindNumberRepaired(NTS_chromosome_0hr_plus, NTS_position_0hr_plus, NTS_counts_2hr_plus,NTS_counts_0hr_plus, file15)
TS_repaired_plus_result = FindNumberRepaired(TS_chromosome_0hr_plus, TS_position_0hr_plus, TS_counts_2hr_plus,TS_counts_0hr_plus, file16)

NTS_repaired_plus = NTS_repaired_plus_result[0]
TS_repaired_plus = TS_repaired_plus_result[0]

NTS_CPD_plus = NTS_repaired_plus_result[1]
TS_CPD_plus = TS_repaired_plus_result[1]

file15.close()
file16.close()

file17 = open("NTS_repaired_fraction_plus", 'w+')
file18 = open("TS_repaired_fraction_plus", 'w+')


NTS_fraction_repaired_plus = FindFractionRepaired(NTS_chromosome_0hr_plus, NTS_position_0hr_plus, NTS_counts_2hr_plus,NTS_counts_0hr_plus, file17)
TS_fraction_repaired_plus = FindFractionRepaired(TS_chromosome_0hr_plus, TS_position_0hr_plus, TS_counts_2hr_plus,TS_counts_0hr_plus, file18)

file17.close()
file18.close()

NTS_repaired2_plus = []
for key in NTS_repaired_plus:
    NTS_repaired2_plus.append(NTS_repaired_plus[key])

TS_repaired2_plus = []
for key in TS_repaired_plus:
    TS_repaired2_plus.append(TS_repaired_plus[key])



NTS_totalfraction_repaired = FindTotalFractionRepaired(NTS_chromosome_0hr, NTS_position_0hr,NTS_repaired2, NTS_repaired2_plus,NTS_counts_0hr, NTS_counts_0hr_plus)
TS_totalfraction_repaired = FindTotalFractionRepaired(TS_chromosome_0hr, TS_position_0hr,TS_repaired2, TS_repaired2_plus,TS_counts_0hr, TS_counts_0hr_plus)

print(NTS_totalfraction_repaired)
print(TS_totalfraction_repaired)


file19 = open("NTS_repaired_nopol2", 'w+')
file20 = open("TS_repaired_nopol2", 'w+')

NTS_repaired_no2_result = FindNumberRepaired(NTS_chromosome_0hr_no2, NTS_position_0hr_no2, NTS_counts_2hr_no2,NTS_counts_0hr_no2, file19)
TS_repaired_no2_result = FindNumberRepaired(TS_chromosome_0hr_no2, TS_position_0hr_no2, TS_counts_2hr_no2,TS_counts_0hr_no2, file20)

NTS_repaired_no2 = NTS_repaired_no2_result[0]
TS_repaired_no2 = TS_repaired_no2_result[0]

NTS_CPD_no2 = NTS_repaired_no2_result[1]
TS_CPD_no2 = TS_repaired_no2_result[1]


file19.close()
file20.close()

file21 = open("NTS_repaired_fraction_nopol2", 'w+')
file22 = open("TS_repaired_fraction_nopol2", 'w+')


NTS_fraction_repaired_no2 = FindFractionRepaired(NTS_chromosome_0hr_no2, NTS_position_0hr_no2, NTS_counts_2hr_no2,NTS_counts_0hr_no2, file21)
TS_fraction_repaired_no2 = FindFractionRepaired(TS_chromosome_0hr_no2, TS_position_0hr_no2, TS_counts_2hr_no2,TS_counts_0hr_no2, file22)

file21.close()
file22.close()

NTS_repaired2_no2 = []
for key in NTS_repaired_no2:
    NTS_repaired2_no2.append(NTS_repaired_no2[key])

TS_repaired2_no2 = []
for key in TS_repaired_no2:
    TS_repaired2_no2.append(TS_repaired_no2[key])


file23 = open("NTS_repaired_plus_nopol2", 'w+')
file24 = open("TS_repaired_plus_nopol2", 'w+')

NTS_repaired_plus_no2_result = FindNumberRepaired(NTS_chromosome_0hr_plus_no2, NTS_position_0hr_plus_no2, NTS_counts_2hr_plus_no2,NTS_counts_0hr_plus_no2, file23)
TS_repaired_plus_no2_result = FindNumberRepaired(TS_chromosome_0hr_plus_no2, TS_position_0hr_plus_no2, TS_counts_2hr_plus_no2,TS_counts_0hr_plus_no2, file24)

NTS_repaired_plus_no2 = NTS_repaired_plus_no2_result[0]
TS_repaired_plus_no2 = TS_repaired_plus_no2_result[0]

NTS_CPD_plus_no2 = NTS_repaired_plus_no2_result[1]
TS_CPD_plus_no2 = TS_repaired_plus_no2_result[1]

file23.close()
file24.close()

file25 = open("NTS_repaired_fraction_plus_nopol2", 'w+')
file26 = open("TS_repaired_fraction_plus_nopol2", 'w+')


NTS_fraction_repaired_plus_no2 = FindFractionRepaired(NTS_chromosome_0hr_plus_no2, NTS_position_0hr_plus_no2, NTS_counts_2hr_plus_no2,NTS_counts_0hr_plus_no2, file25)
TS_fraction_repaired_plus_no2 = FindFractionRepaired(TS_chromosome_0hr_plus_no2, TS_position_0hr_plus_no2, TS_counts_2hr_plus_no2,TS_counts_0hr_plus_no2, file26)

file25.close()
file26.close()

NTS_repaired2_plus_no2 = []
for key in NTS_repaired_plus_no2:
    NTS_repaired2_plus_no2.append(NTS_repaired_plus_no2[key])

TS_repaired2_plus_no2 = []
for key in TS_repaired_plus_no2:
    TS_repaired2_plus_no2.append(TS_repaired_plus_no2[key])

NTS_totalfraction_repaired_no2 = FindTotalFractionRepaired(NTS_chromosome_0hr_no2, NTS_position_0hr_no2,NTS_repaired2_no2, NTS_repaired2_plus_no2, NTS_counts_0hr_no2,  NTS_counts_0hr_plus_no2)
TS_totalfraction_repaired_no2 = FindTotalFractionRepaired(TS_chromosome_0hr_no2, TS_position_0hr_no2,TS_repaired2_no2, TS_repaired2_plus_no2, TS_counts_0hr_no2,  TS_counts_0hr_plus_no2)

print(NTS_totalfraction_repaired_no2)
print(TS_totalfraction_repaired_no2)


fileq = open('NTS_distances', 'w+')
filer = open('TS_distances', 'w+')
NTS_distances = GetDistances(coordinates, NTS_chromosome_0hr, NTS_chromosome_0hr_plus, NTS_position_0hr,NTS_position_0hr_plus, NTS_counts_0hr, NTS_counts_0hr_plus, fileq)
TS_distances = GetDistances(coordinates, TS_chromosome_0hr, TS_chromosome_0hr_plus, TS_position_0hr,TS_position_0hr_plus, TS_counts_0hr, TS_counts_0hr_plus, filer)



NTS_distances_dict = DistanceDict(NTS_distances)
TS_distances_dict = DistanceDict(TS_distances)

fileq.close()
filer.close()

def GetDistanceFraction(distances, repair_count, repair_count_plus, count_0hr, count_0hr_plus, file):
    distance_dict = {}
    distance_dict2 = {}
    total_count = 0
    repaired_count = 0
    for key in distances:
        total_count += float(key[2])
        repaired_count += repair_count[(key[0], key[1])]
        count = 0
        if distances[key] not in distance_dict.keys():
            if (key[0], key[1]) in repair_count.keys():
                distance_dict[distances[key]] = repair_count[(key[0], key[1])]
                distance_dict2[distances[key]] = float(key[2])
                count = count + 1
            if (key[0], key[1]) in repair_count_plus.keys():
                distance_dict[distances[key]] = repair_count_plus[(key[0], key[1])]
                distance_dict2[distances[key]] = float(key[2])
                count = count + 1
        else:
            if (key[0], key[1]) in repair_count.keys():
                distance_dict[distances[key]] += repair_count[(key[0], key[1])]
                distance_dict2[distances[key]] += float(key[2])
                count = count + 1
            if (key[0], key[1]) in repair_count_plus.keys():
                distance_dict[distances[key]] += repair_count_plus[(key[0], key[1])]
                distance_dict2[distances[key]] += float(key[2])
                count = count + 1
        if count > 1:
            print('Error')


    # for key in distance_dict:
    #     file.write(str(key))
    #     file.write('\n')   

    # for key in distance_dict:
    #     file.write(str(distance_dict[key]/distance_dict2[key]))
    #     file.write('\n')  

    file.write(str(repaired_count/total_count))

    return total_count 


files = open('NTS_distancefraction', 'w+')
filet = open('TS_distancefraction', 'w+')

distance_count = 0
for key in NTS_distances_dict.keys():
    distance_count += GetDistanceFraction(NTS_distances_dict[key], NTS_repaired, NTS_repaired_plus, NTS_CPD, NTS_CPD_plus, files)


for key in TS_distances_dict.keys():
    distance_count += GetDistanceFraction(TS_distances_dict[key], TS_repaired, TS_repaired_plus, TS_CPD, TS_CPD_plus, filet)

files.close()
filet.close()

NTS_genes_total_counts = {}
TS_genes_total_counts = {}

NTS_gene_count = 0
TS_gene_count = 0


for c in range(0, len(NTS_counts_0hr)):
    if NTS_genes_0hr[c] not in NTS_genes_total_counts.keys():
        NTS_genes_total_counts[NTS_genes_0hr[c]] = [NTS_counts_0hr[c]]
    else:
         NTS_genes_total_counts[NTS_genes_0hr[c]].append(NTS_counts_0hr[c])

for key in NTS_genes_total_counts.keys():
    for x in range(0, len(NTS_genes_total_counts[key])):
        NTS_gene_count += float(NTS_genes_total_counts[key][x])




for d in range(0, len(TS_counts_0hr)):
    if TS_genes_0hr[d] not in TS_genes_total_counts.keys():
        TS_genes_total_counts[TS_genes_0hr[d]] = [TS_counts_0hr[d]]
    else:
         TS_genes_total_counts[TS_genes_0hr[d]].append(TS_counts_0hr[d])

for key in TS_genes_total_counts.keys():
    for x in range(0, len(TS_genes_total_counts[key])):
        TS_gene_count += float(TS_genes_total_counts[key][x])


NTS_genes_repaired_counts = {}
TS_genes_repaired_counts = {}
NTS_chromosome_repaired = {}
TS_chromosome_repaired = {}
NTS_position_repaired = {}
TS_position_repaired = {}


for c in range(0, len(NTS_repaired)):
    if NTS_genes_2hr[c] not in NTS_genes_repaired_counts.keys():
        NTS_genes_repaired_counts[NTS_genes_2hr[c]] = [NTS_repaired2[c]]
        NTS_chromosome_repaired[NTS_genes_2hr[c]] = [NTS_chromosome_0hr[c]]
        NTS_position_repaired[NTS_genes_2hr[c]] = [NTS_position_0hr[c]]
    else:
         NTS_genes_repaired_counts[NTS_genes_2hr[c]].append(NTS_repaired2[c])
         NTS_chromosome_repaired[NTS_genes_2hr[c]].append(NTS_chromosome_0hr[c])
         NTS_position_repaired[NTS_genes_2hr[c]].append(NTS_position_0hr[c])
   

for d in range(0, len(TS_repaired)):
    if TS_genes_2hr[d] not in TS_genes_repaired_counts.keys():
        TS_genes_repaired_counts[TS_genes_2hr[d]] = [TS_repaired2[d]]
        TS_chromosome_repaired[TS_genes_2hr[d]] = [TS_chromosome_0hr[d]]
        TS_position_repaired[TS_genes_2hr[d]] = [TS_position_0hr[d]]
    else:
        TS_genes_repaired_counts[TS_genes_2hr[d]].append(TS_repaired2[d])
        TS_chromosome_repaired[TS_genes_2hr[d]].append(TS_chromosome_0hr[d])
        TS_position_repaired[TS_genes_2hr[d]].append(TS_position_0hr[d])




filea = open('NTS_fraction_repaired', 'w+')
fileb = open('TS_fraction_repaired', 'w+')
filec = open('NTS_number_repaired', 'w+')
filed = open('TS_number_repaired', 'w+')


NTS_genes_total_counts_plus = {}
TS_genes_total_counts_plus = {}

for c in range(0, len(NTS_counts_0hr_plus)):
    if NTS_genes_0hr_plus[c] not in NTS_genes_total_counts_plus.keys():
        NTS_genes_total_counts_plus[NTS_genes_0hr_plus[c]] = [NTS_counts_0hr_plus[c]]
    else:
         NTS_genes_total_counts_plus[NTS_genes_0hr_plus[c]].append(NTS_counts_0hr_plus[c])

for key in NTS_genes_total_counts_plus.keys():
    for x in range(0, len(NTS_genes_total_counts_plus[key])):
        NTS_gene_count += float(NTS_genes_total_counts_plus[key][x])


for d in range(0, len(TS_counts_0hr_plus)):
    if TS_genes_0hr_plus[d] not in TS_genes_total_counts_plus.keys():
        TS_genes_total_counts_plus[TS_genes_0hr_plus[d]] = [TS_counts_0hr_plus[d]]
    else:
         TS_genes_total_counts_plus[TS_genes_0hr_plus[d]].append(TS_counts_0hr_plus[d])

for key in TS_genes_total_counts_plus.keys():
    for x in range(0, len(TS_genes_total_counts_plus[key])):
        TS_gene_count += float(TS_genes_total_counts_plus[key][x])



NTS_genes_repaired_counts_plus = {}
TS_genes_repaired_counts_plus = {}
NTS_chromosome_repaired_plus = {}
TS_chromosome_repaired_plus = {}
NTS_position_repaired_plus = {}
TS_position_repaired_plus = {}

for c in range(0, len(NTS_repaired_plus)):
    if NTS_genes_2hr_plus[c] not in NTS_genes_repaired_counts_plus.keys():
        NTS_genes_repaired_counts_plus[NTS_genes_2hr_plus[c]] = [NTS_repaired2_plus[c]]
        NTS_chromosome_repaired_plus[NTS_genes_2hr_plus[c]] = [NTS_chromosome_0hr_plus[c]]
        NTS_position_repaired_plus[NTS_genes_2hr_plus[c]] = [NTS_position_0hr_plus[c]]
    else:
         NTS_genes_repaired_counts_plus[NTS_genes_2hr_plus[c]].append(NTS_repaired2_plus[c])
         NTS_chromosome_repaired_plus[NTS_genes_2hr_plus[c]].append(NTS_chromosome_0hr_plus[c])
         NTS_position_repaired_plus[NTS_genes_2hr_plus[c]].append(NTS_position_0hr_plus[c])
   

for d in range(0, len(TS_repaired_plus)):
    if TS_genes_2hr_plus[d] not in TS_genes_repaired_counts_plus.keys():
        TS_genes_repaired_counts_plus[TS_genes_2hr_plus[d]] = [TS_repaired2_plus[d]]
        TS_chromosome_repaired_plus[TS_genes_2hr_plus[d]] = [TS_chromosome_0hr_plus[d]]
        TS_position_repaired_plus[TS_genes_2hr_plus[d]] = [TS_position_0hr_plus[d]]
    else:
        TS_genes_repaired_counts_plus[TS_genes_2hr_plus[d]].append(TS_repaired2_plus[d])
        TS_chromosome_repaired_plus[TS_genes_2hr_plus[d]].append(TS_chromosome_0hr_plus[d])
        TS_position_repaired_plus[TS_genes_2hr_plus[d]].append(TS_position_0hr_plus[d])
            


NTS_genes_repaired_fraction = {}
TS_genes_repaired_fraction = {}

for key in NTS_genes_total_counts.keys():
    #if key in NTS_genes_total_counts_plus.keys():
    fraction = FindTotalFractionRepaired(NTS_chromosome_repaired[key], NTS_position_repaired[key],NTS_genes_repaired_counts[key], [], NTS_genes_total_counts[key], [])
    #fraction = FindTotalFractionRepaired(NTS_chromosome_repaired[key], NTS_position_repaired[key],NTS_genes_repaired_counts[key], NTS_genes_repaired_counts_plus[key], NTS_genes_total_counts[key], NTS_genes_total_counts_plus[key])
    NTS_genes_repaired_fraction[key] = fraction

for key in NTS_genes_total_counts_plus.keys():
    fraction = FindTotalFractionRepaired(NTS_chromosome_repaired_plus[key], NTS_position_repaired_plus[key],[], NTS_genes_repaired_counts_plus[key], [], NTS_genes_total_counts_plus[key])
    NTS_genes_repaired_fraction[key] = fraction

for key in TS_genes_total_counts.keys():
    #if key in TS_genes_total_counts_plus.keys():
    fraction = FindTotalFractionRepaired(TS_chromosome_repaired[key], TS_position_repaired[key], TS_genes_repaired_counts[key], [], TS_genes_total_counts[key], [])
    TS_genes_repaired_fraction[key] = fraction
        #fraction = FindTotalFractionRepaired(TS_chromosome_repaired[key], TS_position_repaired[key], TS_genes_repaired_counts[key], TS_genes_repaired_counts_plus[key],TS_genes_total_counts[key], TS_genes_total_counts_plus[key])
        #TS_genes_repaired_fraction[key] = fraction
for key in TS_genes_total_counts_plus.keys():
    fraction = FindTotalFractionRepaired(TS_chromosome_repaired_plus[key], TS_position_repaired_plus[key], [], TS_genes_repaired_counts_plus[key],[], TS_genes_total_counts_plus[key])
    TS_genes_repaired_fraction[key] = fraction

filee = open('NTS_fraction_repaired_plus', 'w+')
filef = open('TS_fraction_repaired_plus', 'w+')
fileg = open('NTS_number_repaired_plus', 'w+')
fileh = open('TS_number_repaired_plus', 'w+')


NTS_genes_total_counts_no2 = {}
TS_genes_total_counts_no2 = {}

for c in range(0, len(NTS_counts_0hr_no2)):
    if NTS_genes_0hr_no2[c] not in NTS_genes_total_counts_no2.keys():
        NTS_genes_total_counts_no2[NTS_genes_0hr_no2[c]] = [NTS_counts_0hr_no2[c]]
    else:
         NTS_genes_total_counts_no2[NTS_genes_0hr_no2[c]].append(NTS_counts_0hr_no2[c])


for d in range(0, len(TS_counts_0hr_no2)):
    if TS_genes_0hr_no2[d] not in TS_genes_total_counts_no2.keys():
        TS_genes_total_counts_no2[TS_genes_0hr_no2[d]] = [TS_counts_0hr_no2[d]]
    else:
         TS_genes_total_counts_no2[TS_genes_0hr_no2[d]].append(TS_counts_0hr_no2[d])



NTS_genes_repaired_counts_no2 = {}
TS_genes_repaired_counts_no2 = {}
NTS_chromosome_repaired_no2 = {}
TS_chromosome_repaired_no2 = {}
NTS_position_repaired_no2 = {}
TS_position_repaired_no2 = {}

for c in range(0, len(NTS_repaired_no2)):
    if NTS_genes_2hr_no2[c] not in NTS_genes_repaired_counts_no2.keys():
        NTS_genes_repaired_counts_no2[NTS_genes_2hr_no2[c]] = [NTS_repaired2_no2[c]]
        NTS_chromosome_repaired_no2[NTS_genes_2hr_no2[c]] = [NTS_chromosome_0hr_no2[c]]
        NTS_position_repaired_no2[NTS_genes_2hr_no2[c]] = [NTS_position_0hr_no2[c]]
    else:
         NTS_genes_repaired_counts_no2[NTS_genes_2hr_no2[c]].append(NTS_repaired2_no2[c])
         NTS_chromosome_repaired_no2[NTS_genes_2hr_no2[c]].append(NTS_chromosome_0hr_no2[c])
         NTS_position_repaired_no2[NTS_genes_2hr_no2[c]].append(NTS_position_0hr_no2[c])
   

for d in range(0, len(TS_repaired_no2)):
    if TS_genes_2hr_no2[d] not in TS_genes_repaired_counts_no2.keys():
        TS_genes_repaired_counts_no2[TS_genes_2hr_no2[d]] = [TS_repaired2_no2[d]]
        TS_chromosome_repaired_no2[TS_genes_2hr_no2[d]] = [TS_chromosome_0hr_no2[d]]
        TS_position_repaired_no2[TS_genes_2hr_no2[d]] = [TS_position_0hr_no2[d]]
    else:
        TS_genes_repaired_counts_no2[TS_genes_2hr_no2[d]].append(TS_repaired2_no2[d])
        TS_chromosome_repaired_no2[TS_genes_2hr_no2[d]].append(TS_chromosome_0hr_no2[d])
        TS_position_repaired_no2[TS_genes_2hr_no2[d]].append(TS_position_0hr_no2[d])
            




filei = open('NTS_fraction_repaired_nopol2', 'w+')
filej = open('TS_fraction_repaired_nolpol2', 'w+')
filek = open('NTS_number_repaired_nopol2', 'w+')
filel = open('TS_number_repaired_nopol2', 'w+')


NTS_genes_total_counts_plus_no2 = {}
TS_genes_total_counts_plus_no2 = {}

for c in range(0, len(NTS_counts_0hr_plus_no2)):
    if NTS_genes_0hr_plus_no2[c] not in NTS_genes_total_counts_plus_no2.keys():
        NTS_genes_total_counts_plus_no2[NTS_genes_0hr_plus_no2[c]] = [NTS_counts_0hr_plus_no2[c]]
    else:
         NTS_genes_total_counts_plus_no2[NTS_genes_0hr_plus_no2[c]].append(NTS_counts_0hr_plus_no2[c])


for d in range(0, len(TS_counts_0hr_plus_no2)):
    if TS_genes_0hr_plus_no2[d] not in TS_genes_total_counts_plus_no2.keys():
        TS_genes_total_counts_plus_no2[TS_genes_0hr_plus_no2[d]] = [TS_counts_0hr_plus_no2[d]]
    else:
         TS_genes_total_counts_plus_no2[TS_genes_0hr_plus_no2[d]].append(TS_counts_0hr_plus_no2[d])


NTS_genes_repaired_counts_plus_no2 = {}
TS_genes_repaired_counts_plus_no2 = {}
NTS_chromosome_repaired_plus_no2 = {}
TS_chromosome_repaired_plus_no2 = {}
NTS_position_repaired_plus_no2 = {}
TS_position_repaired_plus_no2 = {}

for c in range(0, len(NTS_repaired_plus_no2)):
    if NTS_genes_2hr_plus_no2[c] not in NTS_genes_repaired_counts_plus_no2.keys():
        NTS_genes_repaired_counts_plus_no2[NTS_genes_2hr_plus_no2[c]] = [NTS_repaired2_plus_no2[c]]
        NTS_chromosome_repaired_plus_no2[NTS_genes_2hr_plus_no2[c]] = [NTS_chromosome_0hr_plus_no2[c]]
        NTS_position_repaired_plus_no2[NTS_genes_2hr_plus_no2[c]] = [NTS_position_0hr_plus_no2[c]]
    else:
         NTS_genes_repaired_counts_plus_no2[NTS_genes_2hr_plus_no2[c]].append(NTS_repaired2_plus_no2[c])
         NTS_chromosome_repaired_plus_no2[NTS_genes_2hr_plus_no2[c]].append(NTS_chromosome_0hr_plus_no2[c])
         NTS_position_repaired_plus_no2[NTS_genes_2hr_plus_no2[c]].append(NTS_position_0hr_plus_no2[c])
   

for d in range(0, len(TS_repaired_plus_no2)):
    if TS_genes_2hr_plus_no2[d] not in TS_genes_repaired_counts_plus_no2.keys():
        TS_genes_repaired_counts_plus_no2[TS_genes_2hr_plus_no2[d]] = [TS_repaired2_plus_no2[d]]
        TS_chromosome_repaired_plus_no2[TS_genes_2hr_plus_no2[d]] = [TS_chromosome_0hr_plus_no2[d]]
        TS_position_repaired_plus_no2[TS_genes_2hr_plus_no2[d]] = [TS_position_0hr_plus_no2[d]]
    else:
        TS_genes_repaired_counts_plus_no2[TS_genes_2hr_plus_no2[d]].append(TS_repaired2_plus_no2[d])
        TS_chromosome_repaired_plus_no2[TS_genes_2hr_plus_no2[d]].append(TS_chromosome_0hr_plus_no2[d])
        TS_position_repaired_plus_no2[TS_genes_2hr_plus_no2[d]].append(TS_position_0hr_plus_no2[d])
            


NTS_genes_repaired_fraction_no2 = {}
TS_genes_repaired_fraction_no2 = {}

for key in NTS_genes_total_counts_no2.keys():
    #if key in NTS_genes_total_counts_plus_no2.keys():
    #fraction = FindTotalFractionRepaired(NTS_chromosome_repaired_no2[key], NTS_position_repaired_no2[key],NTS_genes_repaired_counts_no2[key], NTS_genes_repaired_counts_plus_no2[key], NTS_genes_total_counts_no2[key],NTS_genes_total_counts_plus_no2[key])
    fraction = FindTotalFractionRepaired(NTS_chromosome_repaired_no2[key], NTS_position_repaired_no2[key],NTS_genes_repaired_counts_no2[key], [], NTS_genes_total_counts_no2[key],[])
    NTS_genes_repaired_fraction_no2[key] = fraction
   
for key in NTS_genes_total_counts_plus_no2.keys():
    fraction =FindTotalFractionRepaired(NTS_chromosome_repaired_plus_no2[key], NTS_position_repaired_plus_no2[key],[], NTS_genes_repaired_counts_plus_no2[key], [],NTS_genes_total_counts_plus_no2[key])
    NTS_genes_repaired_fraction_no2[key] = fraction   

for key in TS_genes_total_counts_no2.keys():
    #if key in NTS_genes_total_counts_plus_no2.keys():
    #fraction = FindTotalFractionRepaired(NTS_chromosome_repaired_no2[key], NTS_position_repaired_no2[key],NTS_genes_repaired_counts_no2[key], NTS_genes_repaired_counts_plus_no2[key], NTS_genes_total_counts_no2[key],NTS_genes_total_counts_plus_no2[key])
    fraction = FindTotalFractionRepaired(TS_chromosome_repaired_no2[key], TS_position_repaired_no2[key],TS_genes_repaired_counts_no2[key], [], TS_genes_total_counts_no2[key],[])
    TS_genes_repaired_fraction_no2[key] = fraction
   
for key in TS_genes_total_counts_plus_no2.keys():
    fraction =FindTotalFractionRepaired(TS_chromosome_repaired_plus_no2[key], TS_position_repaired_plus_no2[key],[], TS_genes_repaired_counts_plus_no2[key], [],TS_genes_total_counts_plus_no2[key])
    TS_genes_repaired_fraction_no2[key] = fraction   



filem = open('NTS_fraction_repaired_plus_nopol2', 'w+')
filen = open('TS_fraction_repaired_plus_nopol2', 'w+')
fileo = open('NTS_number_repaired_plus_nopol2', 'w+')
filep = open('TS_number_repaired_plus_nopol2', 'w+')



def PrintGeneCounts(total_dict, repair_dict, fraction_dict, file, file2):
    total_counts = []
    counts = []
    for key in total_dict.keys():
            count = 0
            for i in range(0, len(key)):
                count = count + total_dict[key][i]
            file.write(str(count))
            total_counts.append(count)
    for key in repair_dict.keys():
        file.write(key)
        file.write('\n')
    for key in repair_dict.keys():
        count = 0
        for i in range(0, len(key)):
            count = count + repair_dict[key][i]
        file.write(str(count))
        counts.append(count)
        file.write('\n')
        file2.write(str(fraction_dict[key]))
        file2.write('\n')
    return counts


PrintGeneCounts(NTS_genes_total_counts, NTS_genes_repaired_counts, NTS_genes_repaired_fraction, filec, filea)
PrintGeneCounts(TS_genes_total_counts, TS_genes_repaired_counts, TS_genes_repaired_fraction, filed, fileb)
PrintGeneCounts(NTS_genes_total_counts_no2, NTS_genes_repaired_counts_no2, NTS_genes_repaired_fraction_no2, filek, filei)
PrintGeneCounts(TS_genes_total_counts_no2, TS_genes_repaired_counts_no2, TS_genes_repaired_fraction_no2, filel, filej)


filea.close()
fileb.close()
filec.close()
filed.close()
filee.close()
filef.close()
fileg.close()
fileh.close()
filei.close()
filej.close()
filek.close()
filel.close()
filem.close()
filen.close()
fileo.close()
filep.close()








    