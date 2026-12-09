#ifndef SEED_SPOOL_H
#define SEED_SPOOL_H
#include <stdint.h>

/* All ranks open one POSIX file on shared storage. Each owns a page-aligned
 * region; readers address immutable byte ranges after the publication barrier. */
typedef struct {
    int fd;
    int64_t base, length;
    unsigned char *mapping;
} SeedSpool;

SeedSpool seed_spool_open(const char *root_directory, int64_t length, int rank, int ranks);
void seed_spool_publish(SeedSpool *spool);
void seed_spool_read(const SeedSpool *spool, int64_t offset, unsigned char *dst, int bytes);
#endif
