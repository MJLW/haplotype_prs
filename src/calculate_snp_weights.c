#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <time.h>

#include "snp.h"


#define INHOUSE_AF "COHORT_AF"
#define AF_FC_THRESHOLD 0.3
#define OUTPUT_HEADER_LINE "CHROM\tPOS\tREF\tALT\tAF\tBETA\tGT\n"

int snp_find_matching_vcf(const SNP snp, bcf1_t *v, htsFile *vcf, bcf_hdr_t *header) {
    const int rid = bcf_hdr_name2id(header, snp.chr);
    int matched_allele = -1;

    // Find matching VCF record
    do {
        // Match region
        if (v->rid != rid || v->pos != snp.pos) continue;

        // Match REF alleles
        bcf_unpack(v, BCF_UN_STR);
        if (v->rlen > 1 || snp.effect != v->d.allele[0][0]) continue;

        // Match ALT alleles
        for (int i = 0; i < v->n_allele; i++) {
            if (snp.other != v->d.allele[i][0] && strnlen(v->d.allele[i], 2) != 1) continue;

            matched_allele = i;
        }
    } while ((rid > v->rid || (rid == v->rid && snp.pos > v->pos)) && bcf_read(vcf, header, v) >= 0);

    return matched_allele;
}

int get_cohort_frequency(const bcf_hdr_t *header, const bcf1_t *v, const int allele_index, float *out_af) {
    bcf_unpack((bcf1_t *)v, BCF_UN_INFO);

    float *values = NULL;
    int n = 0;

    int ret = bcf_get_info_float(header, (bcf1_t *)v, INHOUSE_AF, &values, &n);

    // Return AF of 0.0 if there is no tag.
    if (ret < 0) {
        fprintf(stderr, "Could not find COHORT_AF for %s:%i, defaulting to AF of 0.\n", bcf_hdr_id2name(header, v->rid), v->pos);
        *out_af = 0.0f;
        return EXIT_SUCCESS;
    }

    if (n < allele_index) {
        fprintf(stderr, "Could not index %i for field INFO/%s, only %i values exist. \n", allele_index, INHOUSE_AF, n);
        return EXIT_FAILURE;
    }

    *out_af = values[allele_index];

    return EXIT_SUCCESS;
}

int get_calls(const bcf_hdr_t *header, const bcf1_t *v, const int allele_index, char out_call[4]) {
    bcf_unpack((bcf1_t *) v, BCF_UN_FMT);

    int32_t *gt_arr = NULL;
    int ngt_arr = 0;

    int ngt = bcf_get_genotypes(header, (bcf1_t *) v, &gt_arr, &ngt_arr);

    if (ngt <= 0) {
        fprintf(stderr, "Could not find FORMAT/GT\n");
        return EXIT_FAILURE;
    }

    if (bcf_gt_is_missing(gt_arr[0]) & bcf_gt_is_missing(gt_arr[1])) {
        snprintf(out_call, 4, "./.");
    } else if (bcf_gt_is_missing(gt_arr[0])) {
        snprintf(
            out_call, 4, ".%c%i", 
            bcf_gt_is_phased(gt_arr[1]) ? '|' : '/',
            bcf_gt_allele(gt_arr[1]) == allele_index);
    } else if (bcf_gt_is_missing(gt_arr[1])) {
        snprintf(
            out_call, 4, "%i%c.", 
            bcf_gt_allele(gt_arr[0]) == allele_index,
            bcf_gt_is_phased(gt_arr[1]) ? '|' : '/');
    } else {
        snprintf(
                out_call, 4, "%i%c%i", 
                bcf_gt_allele(gt_arr[0]) == allele_index,
                bcf_gt_is_phased(gt_arr[1]) ? '|' : '/',
                bcf_gt_allele(gt_arr[1]) == allele_index);
    }

    return EXIT_SUCCESS;
}

int main(int argc, char *args[]) {
    if (argc != 4) {
        fprintf(stdout, "./fix_snps <gwas_snps> <vcf> <output>\n");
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

    const char *vcf_path = args[2];
    htsFile *vcf = bcf_open(vcf_path, "r");
    if (vcf == NULL) {
        fprintf(stderr, "Could not open vcf file: %s\n", vcf_path);
        fclose(snps);
        return EXIT_FAILURE;
    }

    bcf_hdr_t *header = bcf_hdr_read(vcf);
    if (header == NULL) {
        fprintf(stderr, "Could not read vcf header from file: %s\n", vcf_path);
        bcf_close(vcf);
        fclose(snps);
        return EXIT_FAILURE;
    }

    const char *output_path = args[3];
    FILE *output = fopen(output_path, "w");
    if (output == NULL) {
        fprintf(stderr, "Could not open output file: %s\n", output_path);
        bcf_hdr_destroy(header);
        bcf_close(vcf);
        fclose(snps);
    }

    fprintf(output, OUTPUT_HEADER_LINE);

    /*
     * PREPARE SNPs file for reading
     */
    char buffer[BUFFER_SIZE];

    // Skip header
    if (fgets(buffer, BUFFER_SIZE, snps) == NULL) {
        fprintf(stderr, "Could not read header from file: %s\n", snp_path);
        fclose(snps);
        return EXIT_FAILURE;
    }

    bcf1_t *v = bcf_init();

    while(fgets(buffer, BUFFER_SIZE, snps) != NULL) {
        buffer[strcspn(buffer, "\n")] = '\0';

        SNP snp;
        if (snp_parse(buffer, &snp) == EXIT_FAILURE) {
            fclose(output);
            bcf_hdr_destroy(header);
            bcf_close(vcf);
            fclose(snps);
            return EXIT_FAILURE;
        }

        int matched_allele = snp_find_matching_vcf(snp, v, vcf, header);

        char line[BUFFER_SIZE];
        snp_format(snp, line);

        // Could not find matching VCF record for SNP
        if (matched_allele == -1) {
            strcat(line, "\t./.");
            fprintf(output, "%s\n", line);
            continue;
        }

        // Check allele frequency FC against threshold
        float af;
        if (get_cohort_frequency(header, v, matched_allele - 1, &af) == EXIT_FAILURE) {
            fclose(output);
            bcf_hdr_destroy(header);
            bcf_close(vcf);
            fclose(snps);
            return EXIT_FAILURE;
        }

        if (fabs(af - snp.af) > AF_FC_THRESHOLD) {
            strcat(line, "\t./.");
            fprintf(output, "%s\n", line);
            continue;
        }

        // Find GT
        char calls[4];
        if(get_calls(header, v, matched_allele, calls) == EXIT_FAILURE) {
            fclose(output);
            bcf_hdr_destroy(header);
            bcf_close(vcf);
            fclose(snps);
            return EXIT_FAILURE;
        }

        strcat(line, "\t");
        strncat(line, calls, 4);
        fprintf(output, "%s\n", line);

    }

    fclose(snps);
    bcf_close(vcf);
    bcf_hdr_destroy(header);
    fclose(output);

    return EXIT_SUCCESS;
}
