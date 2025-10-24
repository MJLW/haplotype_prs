#include "snp.h"

int snp_parse(const char buffer[BUFFER_SIZE], SNP *out_snp) {
    SNP snp;
    snp.error = 0;

    char *segment_start = (char *) buffer;
    for (int column_index = 0; segment_start - buffer < BUFFER_SIZE; column_index++) {
        if (segment_start[0] == '\0') break;

        char *segment_end = strchr(segment_start, SEPARATOR);

        switch(column_index) {
            case CHR:
                memcpy(snp.chr, segment_start, segment_end - segment_start);
                snp.chr[segment_end - segment_start] = '\0';
                break;
            case POS:
                snp.pos = strtol(segment_start, &segment_end, 10) - 1; // Use zero-based base 10
                break;
            case EFFECT:
                snp.effect = segment_start[0];
                break;
            case OTHER:
                snp.other = segment_start[0];
                break;
            case AF:
                snp.af = strtod(segment_start, &segment_end);
                break;
            case BETA:
                snp.beta = strtod(segment_start, &segment_end);
                break;
            default:
                fprintf(stderr, "Could not parse line: %s\n", buffer);
                return EXIT_FAILURE;
        }

        segment_start = segment_end + 1; // Skip over the separator.
    }

    *out_snp = snp;
    return EXIT_SUCCESS;
}

void snp_reverse(SNP *snp) {
    const char tmp = snp->other;
    snp->other = snp->effect;
    snp->effect = tmp;

    snp->af = 1 - snp->af;
    snp->beta = -1 * snp->beta;
}

int snp_match_reference(SNP *snp, faidx_t *fai) {
    if (!faidx_has_seq(fai, snp->chr)) {
        fprintf(stderr, "Sequence with name %s does not exist in fasta file\n", snp->chr);
        return EXIT_FAILURE;
    }

    int len;
    char *ref = faidx_fetch_seq(fai, snp->chr, snp->pos, snp->pos, &len);
    if (len != 1) {
        fprintf(stderr, "Could not fetch region %s:%li-%li from fasta file\n", snp->chr, snp->pos+1, snp->pos+1);
        return EXIT_FAILURE;
    }

    const char ref_base = ref[0];
    free(ref);

    // Check SNP against reference and fix if necessary and possible
    if (snp->effect != ref_base && snp->other != ref_base) {
        snp->error = UNMATCHED;
        return EXIT_FAILURE;
    }

    // Reverse snp effect
    if (snp->other == ref_base) {
        snp_reverse(snp);
    }

    // Convert from ref to alt frequency
    snp->af = 1 - snp->af;

    return EXIT_SUCCESS;
}

void snp_format(const SNP snp, char *line) {
    snprintf(line, BUFFER_SIZE, "%s\t%li\t%c\t%c\t%f\t%f", snp.chr, snp.pos+1, snp.effect, snp.other, snp.af, snp.beta);
}

void snp_write(FILE *output, const SNP snp) {
    char line[BUFFER_SIZE];
    snp_format(snp, line);

    fprintf(output, "%s\n", line);
}
