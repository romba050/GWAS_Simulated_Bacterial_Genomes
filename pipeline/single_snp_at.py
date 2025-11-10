
# Single-SNP association testing
# Traditional analysis: LMM(all)

# First, let's run a standard LMM analysis in which the GSM uses (almost) all available SNPs. The model for this analysis is called LMM(all) in Widmer et al., Scientific Reports 2014. We'll apply this model to the simulated data in ../folder_name.

# When using a linear mixed model for association analysis, it is important to avoid proximal contamination (Lippert et al., Nat Meth 2011). To understand proximal contamination, first note that a LMM with no fixed effects, using a realized relationship matrix for the GSM (as FaST-LMM does), is mathematically equivalent to linear regression of the SNPs on the phenotype, with weights integrated over independent Normal distributions having the same variance (e.g., Hayes et al., Genet Res 2009). That is, a LMM using a given set of SNPs for the GSM is equivalent to a form of linear regression using those SNPs as covariates to correct for confounding. This equivalence implies that, when testing a given SNP, that SNP (and SNPs physically close to it) should be excluded from the computation of the GSM. If not, when testing a particular SNP, we would also be using that same SNP as a covariate, making the log likelihood of the null model higher than it should be, thus leading to deflation of the test statistic and loss of power.

# Excluding the SNP you are testing and those SNPs in close proximity to it from the GSM in a naive way is extremely computationally expensive. A computationally efficient approach for performing the exclusion is to use a GSM computed from all but chromosome i
# when testing SNPs on chromosome i (Lippert et al., Nat Meth 2011). We call this approach leave out one chromosome (LOOC). The analysis here does this.

import matplotlib
matplotlib.use('Agg') # Force matplotlib to not use any Xwindows backend. Else manhattan_plot will throw RuntimeError: Invalid DISPLAY variable
import matplotlib.pyplot as plt
# pylab.ion() # interactive mode on -> makes the backend show plots as soon as they are called, instead of blocking them until user closes window

# import library for arguments
import sys

# set up data
if len(sys.argv) < 2:
	print("Usage: python2 single_snp_at.py io_folder_name")	# name of folder which is at the same time input as well as output folder
	sys.exit()

# import the algorithm
from fastlmm.association import single_snp	# takes +/- 1min40 to load 

from pysnptools.snpreader import Bed

import fastlmm.util.util as flutil

#_______________________

#


##############################
#folder = raw_input("Please enter name of folder where SNPs.<suffix> and pheno.txt files are stored.\n> ")

io_folder = sys.argv[1]

# FaSTLMM needs .bed, .bim, .fam, pheno.txt files (optionally covariant.txt file)?
bed_fn = "{}/pheno_assigned/SNPs".format(io_folder)
pheno_fn = "{}/pheno_assigned/pheno.txt".format(io_folder)
#cov_fn = "output/{}/pheno.txt".format(folder)

# run gwas
###################################################################
# API: single_snp(test_snps, pheno, K0=None, K1=None, mixing=None, covar=None, covar_by_chrom=None, leave_out_one_chrom=True, output_file_name=None, h2=None, log_delta=None, cache_file=None, GB_goal=None, interact_with_snp=None, force_full_rank=False, force_low_rank=False, G0=None, G1=None, runner=None)
# test_snps (a SnpReader or a string) - SNPs to test. Can be any SnpReader. If you give a string, it should be the base name of a set of PLINK Bed-formatted files. (For backwards compatibility can also be dictionary with keys 'vals', 'iid', 'header')
# pheno (a SnpReader or a string) - A single phenotype: Can be any SnpReader, for example, Pheno or SnpData. If you give a string, it should be the file name of a PLINK phenotype-formatted file. Any IIDs with missing values will be removed. (For backwards compatibility can also be dictionary with keys 'vals', 'iid', 'header')

#results_df = single_snp(bed_fn,  pheno_fn, covar=cov_fn)
print("single_snp function started")
results_df = single_snp(bed_fn,  pheno_fn, output_file_name="{}/results.ods".format(io_folder))
print("single_snp function terminated")

#print("results_df.head Zwischenergebnis: \n" + results_df.head(n=10))


# manhattan plot

# import pylab
# pylab.ion() # interactive mode on -> makes the backend show plots as soon as they are called, instead of blocking them until user closes window
# import fastlmm.util.util as flutil
# print("manhatten plot")
# flutil.manhattan_plot(results_df.as_matrix(["Chr", "ChrPos", "PValue"]), pvalue_line=1e-5, xaxis_unit_bp=False)
# pylab.show()
# print("manhatten plot terminates")

print("manhattan_plot function started")
#flutil.manhattan_plot(results_df.as_matrix(["Chr", "ChrPos", "PValue"]), pvalue_line=1e-50, xaxis_unit_bp=False)
flutil.manhattan_plot(results_df.as_matrix(["Chr", "ChrPos", "PValue"]), pvalue_line=1e-60, vline_significant=True, marker="x", xaxis_unit_bp=False)

plt.savefig('{}/manhattan_plot.png'.format(io_folder))
#plt.show()
print("manhattan_plot function terminated")

# def manhattan_plot(chr_pos_pvalue_array,pvalue_line=None,plot_threshold=1.0,vline_significant=False,marker="o", chromosome_starts=None, xaxis_unit_bp=True, alpha=0.5):
#     """
#     Function to create a Manhattan plot.  See http://en.wikipedia.org/wiki/Manhattan_plot.

#     Args:
#         chr_pos_pvalue_array:   an n x 3 numpy array. The three columns are the chrom number 
#                                 (as a number), the position, and pvalue.
#                                 :type chr_pos_pvalue_array: numpy array
#         pvalue_line:            (Default: None). If given, draws a line at that PValue.
#                                 :type pvalue_line: a 'pheno dictionary' or a string
#         plot_threshold:         plot only SNPs that achieve a P-value smaller than pvalue_threshold
#                                 to speed up plotting
#         vline_significant:      boolean. Draw a vertical line at each significant Pvalue?
#                                 :rtype: none, but changes the global current figure.
#         marker:                 marker for the scatter plot. default: "o"
#         chromosome_starts:      [Nchrom x 3] ndarray: chromosome, cumulative start position, cumulative stop position
#                                 cumulative chromosome starts, for plotting. If None (default), this is estimated from data
#         xaxis_unit_bp:          plot cumulative position in basepair units on x axis? If False, only 
#                                 use rank of SNP positions. (default: True)
#         alpha:                  alpha (opaqueness) for P-value markers in scatterplot (default 0.5)

#     Returns:
#         chromosome_starts       [Nchrom x 3] ndarray: chromosome, cumulative start position, cumulative stop position
#                                 cumulative chromosome starts used in plotting.

# print head of results data frame
import pandas as pd
pd.set_option('display.width', 1000)
#print(pd.describe_option())

#print(pd.options.display.max_columns)
#print(pd.options.display.max_rows)
print("#"*40)
print(results_df.head(n=10))
print("#"*40)

# process = subprocess.Popen("mkdir -p " + io_folder, shell=True)
# 	process.wait()

with open("{}/results_top10.txt".format(io_folder), "w") as result_file:
	result_file.write((results_df.head(n=10)).to_string())

print("########################################")
print("--------------FaSTLMM done--------------")
print("########################################")


