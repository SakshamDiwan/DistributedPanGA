#define _POSIX_C_SOURCE 200809L
#include "seed_spool.h"
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/mman.h>
#include <unistd.h>

static void fail(const char *op)
{
    perror(op);
    MPI_Abort(MPI_COMM_WORLD, 6);
    abort();
}

SeedSpool seed_spool_open(const char *directory, int64_t length, int rank, int ranks)
{
    SeedSpool spool = {.fd = -1, .length = length};
    const long page = sysconf(_SC_PAGESIZE);
    if (page <= 0 || length < 0 || length > INT64_MAX - page) {
        errno = EOVERFLOW;
        fail("seed file region size");
    }
    int64_t span = ((length + page - 1) / page) * page;
    int64_t *spans = malloc((size_t)ranks * sizeof(*spans));
    if (!spans) fail("seed file rank sizes");
    MPI_Allgather(&span, 1, MPI_INT64_T, spans, 1, MPI_INT64_T, MPI_COMM_WORLD);
    int64_t total = 0;
    for (int r = 0; r < ranks; r++) {
        if (r == rank) spool.base = total;
        if (spans[r] > INT64_MAX - total) {
            errno = EOVERFLOW;
            fail("seed file total size");
        }
        total += spans[r];
    }
    free(spans);
    char path[PATH_MAX] = {0};
    if (rank == 0) {
        if (snprintf(path, sizeof(path), "%s/pga-seeds-XXXXXX", directory) >= (int)sizeof(path)) {
            errno = ENAMETOOLONG;
            fail("seed file directory");
        }
        spool.fd = mkstemp(path);
        if (spool.fd < 0) fail("create seed file");
    }
    MPI_Bcast(path, sizeof(path), MPI_CHAR, 0, MPI_COMM_WORLD);
    if (rank != 0) {
        spool.fd = open(path, O_RDWR);
        if (spool.fd < 0) fail("open shared seed file");
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) {
        if (unlink(path) != 0) fail("unlink open seed file");
        if (total && (errno = posix_fallocate(spool.fd, 0, total)) != 0)
            fail("reserve seed file space");
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (length) {
        spool.mapping = mmap(NULL, length, PROT_READ | PROT_WRITE, MAP_SHARED, spool.fd, spool.base);
        if (spool.mapping == MAP_FAILED) fail("map producer region");
    }
    return spool;
}

void seed_spool_publish(SeedSpool *spool)
{
    if (spool->length) {
        if (msync(spool->mapping, spool->length, MS_SYNC) != 0) fail("flush seed file");
        if (munmap(spool->mapping, spool->length) != 0) fail("unmap producer region");
        spool->mapping = NULL;
    }
    /* Caller uses the existing item window publication barrier before reads. */
}

void seed_spool_read(const SeedSpool *spool, int64_t offset, unsigned char *dst, int bytes)
{
    while (bytes > 0) {
        ssize_t n = pread(spool->fd, dst, (size_t)bytes, offset);
        if (n < 0 && errno == EINTR) continue;
        if (n <= 0) {
            if (n == 0) errno = EIO;
            fail("read complete seed range");
        }
        dst += n;
        offset += n;
        bytes -= (int)n;
    }
}
