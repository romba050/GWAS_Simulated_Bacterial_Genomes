# Reads a .phy, and a textfile containing the lists IIDS and sequences. Finds all multiallelic SNPs, asks for a dictionary of relevant SNPs (positions and relevant nucleotide).
# Writes all SNPs into .ped file, and creates an according .map file, along with a pheno.txt file containing the phenotype data given as input.
# Encodes the nucleotides into binary ('A' or 'G') nucleotide-tuples for the ped file, such that plink can be applied onto them, because the plink file guidelines read, for genotypes: "All markers should be biallelic."

# If plink finds more than 2 alleles for a positon, it returns:
# ERROR: Locus snp1 has >2 alleles:
#        individual S003 S003 has genotype [ C C ]
#        but we've already seen [ G ] and [ A ]

# Output: a folder pheno_assigned comprehending:
# - info.txt file: containing the dictionary used, the number of SNPs detected and the number of individuals affected by the phenotype
# - pheno.txt file: containing three columns FID, IID and phenotype int 0/1/2 for unknown/unaffected/affected
# - SNP.* files: .ped, .map, .bed, .bim, .fam, .log .nosex | .ped and .map are written by this script, the rest are output files from applying plink to them


import sys
import numpy
import subprocess
import ast

# the encodeNucleotideX functions encode an X-allelic seqPos of a SNP as several binary SNPs. The binary SNPs are returned in matrix form ("binSNP[i][j]").
# because the sequence indices in Aliview start at one, but string access starts at 0, seqPos-1 is used (0-offset)
def encodeNucleotide2(seqPos):
	#print("encodeNucleotide2({})".format(seqPos))
	binSNP = [[0] for i in range(len(sequences))]	# initialize NSpecies x 1 matrix (vector)
	N = sequences[0][seqPos-1]	# the nucleotide N of the first sequence is the reference for the encoding
	seqCounter = 0
	for seq in sequences:
		if seq[seqPos-1] == N:
			binSNP[seqCounter][0] = '2'
		else:
			binSNP[seqCounter][0] = '1'
		seqCounter += 1
	for i in range(len(sequences)):
		line = []
		for j in range(1):
			line.append(binSNP[i][j])
		#print(line)
	return binSNP

def encodeNucleotide3(seqPos):	# writes binary SNPMatrix row-wise into memory
	#print("encodeNucleotide3({})".format(seqPos))
	binSNP = [[0 for j in range(3)] for i in range(len(sequences))]	# initialize NSpecies x 3 matrix
	N1 = sequences[0][seqPos-1]
	seqCounter = 0
	for seq in sequences:
		if seq[seqPos-1] == N1:	# the first nucleotide read is encoded at the first of 3 positions for this seqPos
			binSNP[seqCounter][0] = '2'
			binSNP[seqCounter][1] = '1'
			binSNP[seqCounter][2] = '1'
		else:

			try:
				if seq[seqPos-1] == N2:	# the second nucleotide read is encoded at the second of 3 positions for this seqPos
					binSNP[seqCounter][0] = '1'
					binSNP[seqCounter][1] = '2'
					binSNP[seqCounter][2] = '1'
				else:
					N3 = seq[seqPos-1]	# the third nucleotide read is encoded at the third of 3 positions for this seqPos
					binSNP[seqCounter][0] = '1'
					binSNP[seqCounter][1] = '1'
					binSNP[seqCounter][2] = '2'

			except NameError:
				N2 = seq[seqPos-1]	# the second nucleotide read is encoded at the second of 3 positions for this seqPos
				binSNP[seqCounter][0] = '1'
				binSNP[seqCounter][1] = '2'
				binSNP[seqCounter][2] = '1'		
		seqCounter += 1
	for i in range(len(sequences)):
		line = []
		for j in range(3):
			line.append(binSNP[i][j])
		#print(line)
	return binSNP

def encodeNucleotide4(seqPos):
	#print("encodeNucleotide4({})".format(seqPos))
	binSNP = [[0 for j in range(4)] for i in range(len(sequences))]	# initialize NSpecies x 4 matrix
	N1 = sequences[0][seqPos-1]
	seqCounter = 0
	for seq in sequences:	# the first nucleotide read is encoded at the first of 4 positions for this seqPos
		if seq[seqPos-1] == N1:
			binSNP[seqCounter][0] = '2'
			binSNP[seqCounter][1] = '1'
			binSNP[seqCounter][2] = '1'
			binSNP[seqCounter][3] = '1'
		else:

			try:
				if seq[seqPos-1] == N2:			# the second nucleotide read is encoded at the second of 4 positions for this seqPos
					binSNP[seqCounter][0] = '1'
					binSNP[seqCounter][1] = '2'
					binSNP[seqCounter][2] = '1'
					binSNP[seqCounter][3] = '1'
				else:

					try:
						if seq[seqPos-1] == N3: # the third nucleotide read is encoded at the third of 4 positions for this seqPos
							binSNP[seqCounter][0] = '1'
							binSNP[seqCounter][1] = '1'
							binSNP[seqCounter][2] = '2'
							binSNP[seqCounter][3] = '1'
						else:
							N4 = seq[seqPos-1]	# the fourth nucleotide read is encoded at the fourth of 4 positions for this seqPos
							binSNP[seqCounter][0] = '1'
							binSNP[seqCounter][1] = '1'
							binSNP[seqCounter][2] = '1'
							binSNP[seqCounter][3] = '2'

					except NameError:
						N3 = seq[seqPos-1]
						binSNP[seqCounter][0] = '1'
						binSNP[seqCounter][1] = '1'
						binSNP[seqCounter][2] = '2'
						binSNP[seqCounter][3] = '1'

			except NameError:
				N2 = seq[seqPos-1]
				binSNP[seqCounter][0] = '1'
				binSNP[seqCounter][1] = '2'
				binSNP[seqCounter][2] = '1'
				binSNP[seqCounter][3] = '1'
				
		seqCounter += 1
	for i in range(len(sequences)):
		line = []
		for j in range(4):
			line.append(binSNP[i][j])
		#print(line)
	return binSNP

# returns the "SNP degree": the number of different nucleotides of the alignment at a given position. If SNPdegree = 1, it is an SNC (constant), if 2 it is biallelic, 3 triallelic, 4 quadrallellic
# positions with with gaps '-' or unknown nucleotides 'X' are not counted as SNPs, the function returns 0 for these.
def SNPdegree(seqPos):
	sigma = "AGCT"
	SNPdegree = 0
	#################### throw away after testing is done to save runtime?
	for seq in sequences:
		try:
			seq[seqPos-1]
		except IndexError:
			print("Some sequence is too short.")
			# print("Index: {}".format(seqPos-1))
			# print("Length of sequence: {}".format(len(seq)))
			# print("Sequence: {}".format(seq)

	####################
	## this is important though in order not to count '-' and X as Nucleotides
		if seq[seqPos-1] not in sigma:	# positions with gaps '-' or unknown nucleotides 'X' are not counted as SNPs
			return 0
	N_seen = []
	for seq in sequences:
		if seq[seqPos-1] not in N_seen:
			#print("Found {} ".format(seq[seqPos-1]))
			SNPdegree+=1
			N_seen.append(seq[seqPos-1])
	if SNPdegree > 4:	# debug: there are only 4 different nucleotides
		print("The SNPdegree of {} at position {} is too big.".format(SNPdegree, seqPos))
	#print(SNPdegree)
	return SNPdegree

# dict[relSNP] = nucleotide which affected individuals have
def assignPheno(dict):	
	affectedSeqs = []	# gathers indices of seq in sequences of affected individuals
	if len(dict) > len(SNP_list):
		raise Exception("Less than {} SNPs found in ped file. Please choose smaller dictionary (with a lower number of relevant SNPs).".format(len(SNP_list)))
	else:
		# if a seq has all the relevant SNPs, we add the position of that seq (with 0-offset) to affectedSeqs, so that we can later put its phenotype to 2
		seqCounter = 0
		for seq in sequences:
			affected = True
			for relSNP in dict:	# relevant SNPs
				#N = sequences[0][relSNP-1] # we choose the nucleotide of the first individual as the relevant SNP (pheno = 2, individual is affected), beware of 0-offset
				if seq[relSNP-1] != dict[relSNP]:	# The sequences (seq) have 0-offset but when writing the dictionary we start at position 1
					affected = False
					continue
			if affected:	# all relevantSNPs have the correct nucleotide
				affectedSeqs.append(seqCounter)
			seqCounter += 1
	return affectedSeqs

def main(input_folder, output_folder, phenotype_str):

	process = subprocess.Popen("mkdir -p " + output_folder, shell=True)
	process.wait()

	with open("{}/info.txt".format(output_folder), "w") as info_file:
		info_file.write("Phenotype dictionary: {}\n".format(phenotype_str))

	print(phenotype_str)

	try:
		phenotype_dictionary = ast.literal_eval(phenotype_str) # evaluates phenotype_dictionary as a dictionary instead of a string
	except (ValueError, SyntaxError):
		print("The entered dictionary is invalid.")
		sys.exit(1)



	print("Reading IIDS and sequences from text file...")

	with open("{}/IIDS_and_sequences".format(input_folder), "r") as text:
	
		lines = text.readlines()
		line1 = lines[0].strip()	# removes whitespace characters from beginning and end of the string (to get rid of " " and "\n" at the end)
		IIDS = line1.split()	# returns a list of all the words in the string using whitespace as seperator
		global sequences	# declare "sequences" as global variable because other functions need access to it
		line2 = lines[1].strip()
		sequences = line2.split()
		assert len(IIDS) == len(sequences), "IIDS_and_sequences textfile corrupted."

	#print(IIDS)
	# for s in sequences:
	# 	print(s)

	#####################################
	print("Searching for SNPs...")
	# SNP_list gathers the positions of all SNPs (according to isSNP definition)
	global SNP_list
	SNP_list = []
	
	# iterate over concatenated DNA positions and check which are SNPs (i.e. the positions where all sequences have more than one possible nucleotide, but none has a gap)
	# seqPos has no 0 offset, thats why I use seqPos-1 in the isSNP function
	for seqPos in range(1, len(sequences[0])+1):
		if SNPdegree(seqPos) > 1:
			SNP_list.append(seqPos)

	######################################## for testing, comment this out to save runtime when you know EVERYTHING in your script is working
	if len(SNP_list) == 0:
		print("#####################################")
		print("No SNPs found in MSA.")
		print("#####################################")
		sys.exit(1)

	biallelicCounter = 0
	triallelicCounter = 0
	quadrallelicCounter = 0
	for SNP in SNP_list:
		if SNPdegree(SNP) == 2:
			biallelicCounter += 1
		elif SNPdegree(SNP) == 3:
			triallelicCounter += 1
		elif SNPdegree(SNP) == 4:
			quadrallelicCounter += 1

	print("#####################################")
	print("{} SNPs have been found over an alignment of length {}. (~ {}%)".format(len(SNP_list), len(sequences[0]), (len(SNP_list)*100)/len(sequences[0])))
	print("")
	print("{} out of {} SNPs are biallelic. (~ {}%)".format(biallelicCounter, len(SNP_list), (biallelicCounter*100)/len(SNP_list)))
	print("{} out of {} SNPs are triallelic. (~ {}%)".format(triallelicCounter, len(SNP_list), (triallelicCounter*100)/len(SNP_list)))
	print("{} out of {} SNPs are quadrallelic. (~ {}%)".format(quadrallelicCounter, len(SNP_list), (quadrallelicCounter*100)/len(SNP_list)))
	print("#####################################")

	#####################################


	#####################################
	# assignPheno

	# dictionary: phenotype[relSNP] = nucleotide which affected individuals have
	# phenotype = {1 : "T", 5 : "A", 10 : "A"}

	print("Assigning phenotypes...")

	affectedSeqs = assignPheno(phenotype_dictionary)

	print("IIDs of affected individuals: {}".format(map(lambda x:"S"+str(x+1), affectedSeqs)))	# +1 because of 0-offset
	print("{} out of {} individuals have the phenotype. (~ {}%)".format(len(affectedSeqs), len(sequences), (len(affectedSeqs)*100)/len(sequences)))

	with open("{}/info.txt".format(output_folder), "a") as info_file:	#n_snps_and_affected_list
		info_file.write("Number of SNPs found: {}\n".format(len(SNP_list)))
		info_file.write("Number of affected individuals: {}\n".format(len(affectedSeqs)))

	#####################################
	
	PID = 0 # paternal id unknown, thus 0
	MID = 0	# maternal id unknown, thus 0
	sex = 0 # no sex for bacteria, thus 0 (1 = male, 2 = female)
	pheno = 1 # default phenotype is unaffected, i.e. 1 (0 = unknown, 2 = affected)

	print("Writing SNPs.ped, SNPs.map and pheno.txt...")


	with open(output_folder + "/SNPs.ped","w") as ped_file:
		ped_file.write("# FID\tIID\tPID\tMID\tsex\tpheno")
		for seqPos in SNP_list:	# this for loop which writes the snp positions in the comment line can probably be omitted
			ped_file.write("\t{}".format(seqPos))
		ped_file.write("\n")

		# determine the dList, the List of degrees of all SNPs, which is needed for the dimensions of the SNPmatrix
		dList = []
		for seqPos in SNP_list:
			d = SNPdegree(seqPos)
			dList.append(d)
		#print("dList = {}".format(dList))
		print("length of dList = {}".format(len(dList)))
		# dimensions of SNPmatrix: #sequences * sum of all d's (sum of all d's = length of binary SNPs)
		lenBin = 0
		for d in dList:
			if d == 2:	# biallelic -> encoded as 1 SNP
				lenBin += 1
			else:	# tri and quadrallelic -> encoded as 3 and 4 SNPs
				lenBin += d
		print("lenBin = {}".format(lenBin))
		SNPmatrix = [[0 for j in range(lenBin)] for i in range(len(sequences))]	# initialize NSpecies x binary SNPs length Matrix to be written in .ped file
		print("SNPmatrix initialized")


		dCounter = 0
		pointer = 0
		for seqPos in SNP_list:
		# again, seqPos from SNP_list have no 0 offset, so -1 is required when accessing the sequencestring
			if dList[dCounter] == 2:
				binSNP = encodeNucleotide2(seqPos)
				for i in range(len(sequences)):
					for j in range(1):
						SNPmatrix[i][pointer+j] = binSNP[i][j]
				pointer += 1
			if dList[dCounter] == 3:
				binSNP = encodeNucleotide3(seqPos)
				for i in range(len(sequences)):
					for j in range(3):
						SNPmatrix[i][pointer+j] = binSNP[i][j]
				pointer += 3
			if dList[dCounter] == 4:
				binSNP = encodeNucleotide4(seqPos)
				for i in range(len(sequences)):
					for j in range(4):
						SNPmatrix[i][pointer+j] = binSNP[i][j]
				pointer += 4
			dCounter += 1

		print("SNPmatrix filled")
		# for i in range(len(sequences)):	# write this in a txt instead of printing it out because the terminal window is to narrow
		# 	line = []
		# 	for j in range(lenBin):
		# 		line.append(SNPmatrix[i][j])
		# 	print(line)

		seqCounter = 0	# this counter is incremented in each IIDS loop, so that sequences[seqCounter] returns the sequence belonging to the current IID
		for IID in IIDS:
			if seqCounter in affectedSeqs:
				pheno = 2
			ped_file.write("{}\t{}\t{}\t{}\t{}\t{}".format(IID, IID, PID, MID, sex, pheno))
			pheno = 1 # reset pheno

			# write the binary SNPmatrix into the ped_file
			for j in range(lenBin):
				#print("seqCounter = {}, j = {}".format(seqCounter, j))
				#print("SNPmatrix[seqCounter][j] = {}".format(SNPmatrix[seqCounter][j]))
				binValue = SNPmatrix[seqCounter][j]
				ped_file.write("\t{} {}".format(binValue, binValue))
			ped_file.write("\n")
			seqCounter += 1

	with open(output_folder + "/SNPs.map","w") as map_file:
		SNPCounter = 0
		for d in dList:
			if d == 2:	# biallelic SNPs are encoded as one column
				map_file.write("Chr1\tsnp{}\t{}\n".format(SNPCounter, SNP_list[SNPCounter]))
			else: # tiallelic and quadrallelic SNPs are encoded as 3/4 columns
				for i in range(d):
					map_file.write("Chr1\tsnp{}.{}\t{}\n".format(SNPCounter, i, SNP_list[SNPCounter]))
			SNPCounter += 1

	with open(output_folder + "/pheno.txt","w") as pheno_file:
		pheno_file.write("FID\tIID\tpheno\n")

		seqCounter = 0
		for IID in IIDS:
			if seqCounter in affectedSeqs:
				pheno = 2
			pheno_file.write("{}\t{}\t{}\n".format(IID, IID, pheno))
			pheno = 1 # reset pheno
			seqCounter += 1


	process = subprocess.Popen("cd " + output_folder + " && plink --noweb --file SNPs --out SNPs --make-bed --map3", shell=True)
	process.wait()

	print("########################################")
	print("--------findSNPs_assignPheno done-------")
	print("########################################")

if len(sys.argv) < 4:
	print("Usage: python2 findSNPs_assignPheno.py input_folder output_folder phenotype_dict_str")
	print("phenotype_dictionary: a dict with the relevant SNP positions as keys and the nucleotide variants of affected individuals as values")
	print("e.g. python2 findSNPs_assignPheno.py test_MSA Output_NSpecies100 \"{1 : 'T', 5 : 'A', 10 : 'A'}\"")
else:
	main(sys.argv[1], sys.argv[2], sys.argv[3])

