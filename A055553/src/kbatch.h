// kbatch.h -- the unit of work handed from the engine to a kernel backend.
#ifndef KBATCH_H
#define KBATCH_H
#include <stddef.h>
#include "kernels.h"

typedef struct kbatch_s {
    const njob_t *nj; size_t nnj;                   // narrow jobs
    const wjob_t *wj; size_t nwj;                   // wide jobs (P < 2^32)
    const w64job_t *xj; size_t nxj;                 // wide jobs (2^32 <= P < 2^64)
    const fjob_t *fj; const ku64 *fcnt; size_t nfj; // AP jobs with their candidate counts
    qhit_t *nh; size_t nnh, capnh;   // narrow hits: .job = index into nj (may carry HIT_FLAG)
    qhit_t *wh; size_t nwh, capwh;   // wide hits:   .job = index into wj
    qhit_t *xh; size_t nxh, capxh;   // wide64 hits: .job = index into xj
    aphit_t *fh; size_t nfh, capfh;  // AP survivors: .job = index into fj
} kbatch_t;

#ifdef __cplusplus
extern "C" {
#endif
// CUDA backend (gpu_backend.cu).  init returns the number of devices in use.
int gpu_backend_init(const ku32 *primes, size_t nprimes, int maxdev);
// Runs the batch on a GPU (blocking, thread-safe).  Returns 1 when done.
int gpu_backend_run(kbatch_t *b, ku64 units);
void gpu_backend_stats(void);
void gpu_backend_shutdown(void);
#ifdef __cplusplus
}
#endif
#endif
