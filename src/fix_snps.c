#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <htslib/faidx.h>

#include "snp.h"

#define BUFFER_SIZE 2048
#define OUTPUT_HEADER_LINE "CHROM\tPOS\tREF\tALT\tAF\tBETA\n"

int main(int argc, char *args[]) {
    if (argc != 4) {
        fprintf(stdout, "./fix_snps <gwas_snps> <ref.fa> <output>\n");
        return EXIT_FAILURE;
    }

    /*
     * PROCESS INPUT ARGS AND OPEN FILE HANDLES
     */
    const char *snp_path = args[1];
    FILE *snps = fopen(snp_path, "r");
    if (snps == NULL) {
        fprintf(stderr, "Could not open file: %s\n", snp_path);
        return EXIT_FAILURE;
    }

    const char *fasta_path = args[2];
    faidx_t *fai = fai_load(fasta_path);
    if (fai == NULL) {
        fprintf(stderr, "Could not open fasta file: %s\n", fasta_path);
        fclose(snps);
        return EXIT_FAILURE;
    }

    const char *output_path = args[3];
    FILE *out_snps = fopen(output_path, "w");
    if (out_snps == NULL) {
        fprintf(stderr, "Could not open file: %s\n", snp_path);
        fclose(snps);
        fai_destroy(fai);
        return EXIT_FAILURE;
    }

    fprintf(out_snps, OUTPUT_HEADER_LINE);

    /*
     * READ FROM SNPS FILE
     */
    char buffer[BUFFER_SIZE];

    // Skip header
    if (fgets(buffer, BUFFER_SIZE, snps) == NULL) {
        fprintf(stderr, "Could not read from file: %s\n", snp_path);
        fclose(snps);
        fai_destroy(fai);
        fclose(out_snps);
        return EXIT_FAILURE;
    }

    // Parse file content and match snp alleles to reference
    while(fgets(buffer, BUFFER_SIZE, snps) != NULL) {
        buffer[strcspn(buffer, "\n")] = '\0';

        SNP snp;
        if (snp_parse(buffer, &snp) == EXIT_FAILURE) {
            fclose(snps);
            fai_destroy(fai);
            fclose(out_snps);
            return EXIT_FAILURE;
        }

        // Handle palindromic ambiguities
        // if (
        //     ((snp.effect == 'A') & (snp.other == 'T')) |
        //     ((snp.effect == 'T') & (snp.other == 'A')) |
        //     ((snp.effect == 'G') & (snp.other == 'C')) | 
        //     ((snp.effect == 'G') & (snp.other == 'C'))
        //     ) {
        //     char line[BUFFER_SIZE];
        //     format_line(snp, line);
        //     fprintf(stdout, "Skipping \"%s\" due to palindromic ambiguity\n", line);
        //     continue; // TODO: Change this for ERDERA
        // }

        int err = snp_match_reference(&snp, fai);
        if (err == EXIT_FAILURE) {
            if (snp.error == UNMATCHED) {
                char line[BUFFER_SIZE];
                snp_format(snp, line);
                fprintf(stdout, "Skipping \"%s\" due to lack of match\n", line);
                continue;
            }

            fclose(snps);
            fai_destroy(fai);
            fclose(out_snps);
        }

        // Output fixed SNP to file
        snp_write(out_snps, snp);
    }

    fclose(snps);
    fai_destroy(fai);

    return EXIT_SUCCESS;
}

