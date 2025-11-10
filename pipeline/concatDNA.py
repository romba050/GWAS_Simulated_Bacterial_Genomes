# reads a .phy file with split lines and concatenates them into a standard .phy which can be read by AliView
# outputs the lists "IIDS" and "sequences" (a byproduct of the parsing of the original .phy) and the new .phy under folder output_name

import sys
import numpy
import subprocess

def main(file_txt, output_name):

	process = subprocess.Popen("mkdir -p " + output_name, shell=True)
	process.wait()

	print("Reading {}...".format(file_txt))

	text = open(file_txt,"r")

	IIDS = []
	global sequences
	sequences = []

	dict = {}
	prevIID = ""
	currentPos = 0
	lenseq = 0

	for line in text:
		line = str(line)
		if line[0] == "\n":	# newline (beginning of new bloc)
			# since we finished a bloc, the currentPos needs to be adjusted in order to know how long gaps should be
			currentPos += lenseq
			# since the last IID in the preceeding bloc could theoretically be the first IID in the following bloc, prevIID needs to be reset
			prevIID = ""
			# In case one IID has been skipped in the preceeding bloc, we need to fill up with gaps.
			for key in dict:
				if (len(dict[key]) < currentPos):
					dict[key] += (lenseq * "-")
					#print("Fixed {}".format(key))
			lenseq = 0 # reset lenseq in case of multiple newlines
			continue


		if line[0].isdigit():	# header line
			header = line.strip('\n')
			headerlist = header.split(' ', 2)

			intTupel = []
			for s in headerlist:
				if s.isdigit():
					intTupel.append(int(s))
			if len(intTupel) > 1:
				numseq = intTupel[0]
				lenseq = intTupel[1]
			else:
				print("Error: {} incorrectly recognized as header.".format(header))
			continue

		if len(line) != 0 and line[0] == 'S':	# sequence line
			IID = line[0:4]
			if IID != prevIID:
				if IID not in dict:
					dict[IID] = (currentPos * "-") + line[16:].strip('\n')	# since this is the first entry for IID, we need to fill up with gaps until the current position
					prevIID = IID
				else:
					dict[IID] = dict[IID] + line[16:].strip('\n') # IID has already been seen. We concatenate the new sequence to the existing.
					prevIID = IID

		else:	# neither newline, nor header, nor sequence line
			print("Error: {} is neither newline, nor header, nor sequence line".format(line)) # either the file contains an unsuspected type of line or the continue commmand doesn't work as intended

	text.close()

	# translate the dictionary into two sorted lists: IIDs and sequences
	for key in sorted(dict.keys()):
		IIDS.append(key)
		sequences.append(dict[key])

	#####################################
	# creates IIDS and sequences
	with open(output_name + "/IIDS_and_sequences", "w") as list_file:
		for IID in IIDS:
			list_file.write("{} ".format(IID))
		list_file.write("\n")
		for seq in sequences:
			list_file.write("{} ".format(seq))
		list_file.write("\n")


	# print("Length of Sequences:")
	# counter = 0
	# for i in IIDS:
	# 	print("{}\t{}".format(i, len(sequences[counter])))
	# 	counter += 1

	print("The lists 'IIDS' and 'sequences' from <MSA>.phy file are saved as text under {}/IIDS_and_sequences".format(output_name))
	#####################################

	#####################################
	# create a text file with all sequences concatenated
	with open(output_name + "/concatDNA.phy", "w") as concatDNA_file:
		concatDNA_file.write("{} {}\n".format(len(IIDS), len(sequences[0])))	# header line
		for i in IIDS: concatDNA_file.write("{}\t{}\n".format(i, dict[i]))	# IIDs and corresponding sequences
	print("Concatenated sequences from <MSA>.phy file saved under {}/concatDNA.phy".format(output_name))
	# process = subprocess.Popen("open " + output_name + "/concatDNA.phy", shell=True)
	# process.wait()
	#####################################
	print("########################################")
	print("--------------concatDNA done------------")
	print("########################################")


if len(sys.argv) < 3:
	print("Usage: python2 concatDNA.py file.phy output_name")
	print("e.g. python2 concatDNA.py test_MSA.phy test_MSA")
else:
	main(sys.argv[1], sys.argv[2])
