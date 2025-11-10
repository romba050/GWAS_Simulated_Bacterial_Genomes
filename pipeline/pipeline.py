
import sys
import subprocess

def main(executables_str, input_folder, output_folder):

	input_folder = "input/{}".format(input_folder)
	output_folder = "output/{}".format(output_folder)
	
	process = subprocess.Popen("mkdir -p {}".format(output_folder), shell=True)	#-p, --parents	no error if existing, make parent directories as needed -> this won't delete an existing directory
	process.wait()

	#process = subprocess.Popen("cp " + " s_aureus_EnsemblBacteria.drw", shell=True)
	#process.wait()

	executable_list = executables_str.split()
	for executable in executable_list:
		if executable not in ['fasta2darwin', 'alfsim', 'concatDNA', 'findSNPs_assignPheno', 'FaSTLMM']:
			print("{} is not executable.".format(executable))
			print("Only fasta2darwin alfsim concatDNA findSNPs_assignPheno and FaSTLMM are allowed as executables.")
			sys.exit(1)

	print(executable_list)

	with open("{}/executables.txt".format(output_folder), "a") as list_file:	# save the executable arguments that pipeline was last called with, so that we know what should have been done even when we can't recover the stdout
		for executable in executable_list:
			list_file.write("{} ".format(executable))
		list_file.write("\n")

	if "findSNPs_assignPheno" in executable_list:	# first save the dictionary that is used for findSNPs_assignPheno, if no dictionary.txt file is in the current environment, exit immediatly
		try:
			text = open("{}/dictionary.txt".format(input_folder), "r")
			dictionary = text.readline().strip()
			print("Dictionary read for phenotype assignment: {}".format(dictionary))
		except:
			print("Please write a dictionary.txt file into this directory for the execution of findSNPs_assignPheno.py.")
			sys.exit(1)

	if "fasta2darwin" in executable_list:
		print("-----------------------fasta2darwin------------------------")
		process = subprocess.Popen("cp" + " {}/s_aureus_EnsemblBacteria.fa".format(input_folder) + " {}/".format(output_folder), shell=True)
		process.wait()

		process = subprocess.Popen("time fasta2darwin" + " {}/s_aureus_EnsemblBacteria.fa".format(output_folder) + " -d", shell=True)
		process.wait()

	if "alfsim" in executable_list:
		print("-------------------------alfsim---------------------------")	# needs .drw (as program argument) and .db (is called in .drw file)
		process = subprocess.Popen("cp" + " {}/s_aureus_EnsemblBacteria.drw".format(input_folder) + " {}/".format(output_folder), shell=True)	# copy .drw from input_folder to output_folder, so that alfsim can be executed in output_folder
		process.wait()

		process = subprocess.Popen("time alfsim" + " s_aureus_EnsemblBacteria.drw".format(output_folder), shell=True, cwd="{}/".format(output_folder))	# alfsim is the only part of the pipeline which doesn't require the output polder as argument, since it is named in the s_aureus_EnsemblBacteria.drw file
		process.wait()

	if "concatDNA" in executable_list:
		print("------------------------concatDNA------------------------")
		# Usage: python2 concatDNA.py file.phy output_name
		# process = subprocess.Popen("time python2 concatDNA.py" + " {}/s_aureus_EnsemblBacteria/MSA/MSA_all_dna.phy".format(output_folder) + " concatDNA" + " && mv -f" + " concatDNA" + " {}/".format(output_folder), shell=True) # 2nd argument of concatDNA.py is the name of its output folder, which contains the IIDs and sequences textfile and the concatenated Phy file
		# process.wait()
		process = subprocess.Popen("time python2 concatDNA.py" + " {}/s_aureus_EnsemblBacteria/MSA/MSA_all_dna.phy".format(output_folder) + " {}/concatDNA".format(output_folder), shell=True) # 2nd argument of concatDNA.py is the name of its output folder, which contains the IIDs and sequences textfile and the concatenated Phy file
		process.wait()

	if "findSNPs_assignPheno" in executable_list:
		print("------------------findSNPs_assignPheno------------------")
		# Usage: python2 findSNPs_assignPheno.py input_folder output_folder phenotype_dict_str
		# process = subprocess.Popen("time python2 new_encoding_3.py" + " {}/concatDNA".format(output_folder) + " pheno_assigned" + " \"{}\"".format(dictionary) + " && mv -f" + " pheno_assigned" + " {}/".format(output_folder), shell=True)	# move output pheno_assigned into general "output" folder, (could ideally be fixed so that this happens in findSNPs_assignPheno.py)
		# process.wait()

		process = subprocess.Popen("time python2 findSNPs_assignPheno.py" + " {}/concatDNA".format(output_folder) + " {}/pheno_assigned".format(output_folder) + " \"{}\"".format(dictionary), shell=True)
		process.wait()
		
	if "FaSTLMM" in executable_list:
		print("------------------------FaSTLMM------------------------")
		# Usage: python2 single_snp_at.py io_folder_name
		process = subprocess.Popen("time python2 single_snp_at.py" + " {}".format(output_folder), shell=True)
		process.wait()

	print("Pipeline done. Files saved under {}.".format(output_folder))		
	print("################################################################################")


def clean(output_folder):
	output_folder = "output/{}".format(output_folder)
	char = raw_input("Are you sure you want to remove the folder {}? (y/n)\n".format(output_folder))
	boolean = False

	if char == 'y':
		boolean = True
	elif char == 'n':
		boolean = False
	else:	# try again
		clean(output_folder)

	if boolean:
		process = subprocess.Popen("rm -rf {}".format(output_folder), shell=True)
		process.wait()
		print("Folder {} was removed.".format(output_folder))
		sys.exit()
	else:
		print("Nothing done. Quitting process.")
		print("################################################################################")

		sys.exit(1)



if sys.argv[1] == "clean" and len(sys.argv) == 3:
	clean(sys.argv[2])

elif len(sys.argv) < 4:
	print("Usage: python2 {} executables_str input_folder output_folder\tor\tpython2 pipeline.py clean input_folder output_folder\tor\tpython2 pipeline.py all input_folder output_folder".format(sys.argv[0]))
	print("e.g. python2 pipeline.py 'fasta2darwin alfsim concatDNA findSNPs_assignPheno FaSTLMM' input output\tor\tpython2 pipeline.py clean output")
	print("If using fasta2darwin, make sure s_aureus_EnsemblBacteria.fa is in input_folder.")
	print("If using alfsim, make sure s_aureus_EnsemblBacteria.drw is in input_folder.")
	print("If using findSNPs_assignPheno, make sure dictionary.txt is in input_folder.")

elif sys.argv[1] == "all" and len(sys.argv) == 4:	# TODO: untested
	main('fasta2darwin alfsim concatDNA findSNPs_assignPheno FaSTLMM', sys.argv[2], sys.argv[3])
elif len(sys.argv) == 4:
	main(sys.argv[1], sys.argv[2], sys.argv[3])
else:
	print("Too many arguments.")
	sys.exit()

		
