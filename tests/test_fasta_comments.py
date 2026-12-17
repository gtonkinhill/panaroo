# test that separate FASTA files starting with ';' comment lines give the
# same presence/absence matrix as the combined GFF3 files
from panaroo.__main__ import main
import numpy as np
import sys
import os
import tempfile


def test_fasta_comments(datafolder):

    with tempfile.TemporaryDirectory() as tmpdir:
        # split the combined GFF3 into separate GFF and FASTA files, adding
        # ';' comment lines before the first FASTA header
        with open(datafolder + "paralog.gff", 'r') as infile:
            gff_string, fasta_string = infile.read().split("##FASTA\n")

        input_list = os.path.join(tmpdir, "input.txt")
        with open(input_list, 'w') as listfile:
            for i in range(3):
                gff_file = os.path.join(tmpdir, "paralog" + str(i) + ".gff")
                fasta_file = os.path.join(tmpdir, "paralog" + str(i) + ".fna")
                with open(gff_file, 'w') as outfile:
                    outfile.write(gff_string)
                with open(fasta_file, 'w') as outfile:
                    outfile.write(";comment line\n")
                    outfile.write(";~key: value\n")
                    outfile.write(fasta_string)
                listfile.write(gff_file + " " + fasta_file + "\n")

        outdir = os.path.join(tmpdir, "out")
        os.mkdir(outdir)

        # run panaroo
        sys.argv = [
            "", "-i", input_list, "-o", outdir, "--clean-mode", 'strict'
        ]
        main()

        # read p/a file
        pa = np.genfromtxt(outdir + "/gene_presence_absence.Rtab",
                           delimiter="\t",
                           skip_header=1)

        assert pa.shape == (5782, 4)
        assert (pa.shape[0] * (pa.shape[1] - 1)) == np.sum(pa[:, 1:])

    return
