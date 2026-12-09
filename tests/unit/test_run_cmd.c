// ============================================================================
// R-05 -- External converter run with a time limit.  See tests/CATALOG.md.
// ============================================================================
//
// THE PROBLEM THIS GUARDS.  pga-mpi-merge and pga-merge used to run
// `ALNtoPAF ... 2>/dev/null` through system(): no time limit, stderr thrown
// away, and a failure printed but ignored (exit 0).  In job 59686567 the
// converter hung for over two hours after the pipeline had finished, and
// there was no log to say why.  run_with_timeout() (src/run_cmd.c) replaces
// system(); these tests drive it with small shell commands instead of
// ALNtoPAF so every outcome can be produced on purpose.
//
// Not covered: RUN_STUCK (a child that survives SIGKILL). That needs a process
// in uninterruptible I/O, which a unit test cannot create on demand.

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

#include "check.h"
#include "run_cmd.h"

static char tmpdir[64];

static void path_in_tmp(char *out, size_t n, const char *name)
{
    snprintf(out, n, "%s/%s", tmpdir, name);
}

static int file_equals(const char *path, const char *want)
{
    char buf[256];
    FILE *f = fopen(path, "r");
    size_t got;
    if (f == NULL) return 0;
    got = fread(buf, 1, sizeof(buf) - 1, f);
    fclose(f);
    buf[got] = '\0';
    return strcmp(buf, want) == 0;
}

static RunResult run_sh(const char *script, double limit, double grace)
{
    char out[128], err[128];
    char *argv[] = { "sh", "-c", (char *) script, NULL };
    path_in_tmp(out, sizeof(out), "out");
    path_in_tmp(err, sizeof(err), "err");
    return run_with_timeout(argv, out, err, limit, grace);
}

static void r05_ok_captures_streams(void)
{
    char out[128], err[128];
    RunResult r = run_sh("echo hello; echo oops >&2", 10, 1);
    path_in_tmp(out, sizeof(out), "out");
    path_in_tmp(err, sizeof(err), "err");
    CHECK_EQ_I(r.status, RUN_OK);
    CHECK_EQ_I(r.exit_code, 0);
    CHECK_MSG(file_equals(out, "hello\n"), "stdout not captured");
    CHECK_MSG(file_equals(err, "oops\n"), "stderr not captured");
}

static void r05_nonzero_exit(void)
{
    RunResult r = run_sh("exit 3", 10, 1);
    CHECK_EQ_I(r.status, RUN_EXIT_NONZERO);
    CHECK_EQ_I(r.exit_code, 3);
}

static void r05_command_not_found(void)
{
    char out[128], err[128];
    char *argv[] = { "pga-no-such-command-r05", NULL };
    path_in_tmp(out, sizeof(out), "out");
    path_in_tmp(err, sizeof(err), "err");
    RunResult r = run_with_timeout(argv, out, err, 10, 1);
    CHECK_EQ_I(r.status, RUN_EXIT_NONZERO);
    CHECK_EQ_I(r.exit_code, 127);
}

static void r05_killed_by_signal(void)
{
    RunResult r = run_sh("kill -SEGV $$", 10, 1);
    CHECK_EQ_I(r.status, RUN_SIGNALED);
    CHECK_EQ_I(r.signal, SIGSEGV);
}

static void r05_timeout_terminates(void)
{
    RunResult r = run_sh("sleep 30", 0.5, 2);
    CHECK_EQ_I(r.status, RUN_TIMEOUT);
    CHECK_MSG(r.elapsed_s < 5, "took %.1f s to stop a 0.5 s limit", r.elapsed_s);
}

// Ignores SIGTERM, so only the SIGKILL escalation can stop it.
static void r05_timeout_escalates_to_kill(void)
{
    RunResult r = run_sh("trap '' TERM; sleep 30", 0.5, 0.5);
    CHECK_EQ_I(r.status, RUN_TIMEOUT);
    CHECK_MSG(r.elapsed_s < 5, "took %.1f s", r.elapsed_s);
}

// The limit applies to the whole process group, including grandchildren.
static void r05_timeout_kills_group(void)
{
    RunResult r = run_sh("sleep 30 & wait", 0.5, 2);
    CHECK_EQ_I(r.status, RUN_TIMEOUT);
    CHECK_MSG(r.elapsed_s < 5, "took %.1f s", r.elapsed_s);
}

static void r05_unwritable_output(void)
{
    char *argv[] = { "true", NULL };
    RunResult r = run_with_timeout(argv, "/nonexistent-dir-r05/out", NULL, 10, 1);
    CHECK_EQ_I(r.status, RUN_SETUP_ERROR);
}

static void r05_timeout_env(void)
{
    unsetenv("PGA_ALNTOPAF_TIMEOUT");
    CHECK(alntopaf_timeout_from_env(600) == 600);
    setenv("PGA_ALNTOPAF_TIMEOUT", "45", 1);
    CHECK(alntopaf_timeout_from_env(600) == 45);
    setenv("PGA_ALNTOPAF_TIMEOUT", "0", 1);
    CHECK(alntopaf_timeout_from_env(600) == 0);      // 0 = no limit
    setenv("PGA_ALNTOPAF_TIMEOUT", "abc", 1);
    CHECK(alntopaf_timeout_from_env(600) == 600);
    setenv("PGA_ALNTOPAF_TIMEOUT", "-5", 1);
    CHECK(alntopaf_timeout_from_env(600) == 600);
    unsetenv("PGA_ALNTOPAF_TIMEOUT");
}

// ----------------------------------------------------------------------------
// R-07 -- Converter temporaries collide across nodes.  See tests/CATALOG.md.
// ALNtoPAF writes "_paf.<pid>.<thread>.paf" in its current directory. Every
// rank used to run it in the shared run directory, and PIDs repeat across
// nodes: in job 62894191 two pairs of ranks overwrote each other's output.
// The children below stand in for ALNtoPAF: each writes its own content to the
// SAME temporary name, waits, and prints the file back.
// ----------------------------------------------------------------------------

// Child script: write $1 to the fixed temporary name after $2 s, print it after $3 s.
#define R07_SCRIPT "sleep \"$2\"; echo \"$1\" > _paf.4242.0.paf; sleep \"$3\"; cat _paf.4242.0.paf"

// Runs two converters concurrently in dirA and dirB; returns 1 if both printed their own content.
static int r07_pair(const char *dirA, const char *dirB)
{
    char outA[128], outB[128];
    path_in_tmp(outA, sizeof(outA), "r07.outA");
    path_in_tmp(outB, sizeof(outB), "r07.outB");
    const char *dirs[2] = { dirA, dirB }, *outs[2] = { outA, outB };
    char *argvA[] = { "sh", "-c", R07_SCRIPT, "sh", "contentA", "0", "0.6", NULL };
    char *argvB[] = { "sh", "-c", R07_SCRIPT, "sh", "contentB", "0.2", "0.4", NULL };
    char *const *argvs[2] = { argvA, argvB };
    pid_t pids[2];
    fflush(NULL);  // children must not repeat buffered output
    for (int k = 0; k < 2; k++) {
        pids[k] = fork();
        if (pids[k] == 0) {
            RunResult r = run_with_timeout_in(argvs[k], dirs[k], outs[k], NULL, 10, 1);
            _exit(r.status == RUN_OK ? 0 : 1);
        }
    }
    int ok = 1;
    for (int k = 0; k < 2; k++) {
        int st = 0;
        waitpid(pids[k], &st, 0);
        if (!WIFEXITED(st) || WEXITSTATUS(st) != 0) ok = 0;
    }
    return ok && file_equals(outA, "contentA\n") && file_equals(outB, "contentB\n");
}

// Control: in one shared directory the second writer overwrites the first.
static void r07_shared_directory_collides(void)
{
    char shared[128];
    path_in_tmp(shared, sizeof(shared), "r07.shared");
    CHECK(mkdir(shared, 0700) == 0);
    CHECK_MSG(!r07_pair(shared, shared), "the control did not collide; the test has no power");
}

// Fix: private directories keep same-named temporaries apart.
static void r07_private_directories_isolate(void)
{
    char a[128], b[128];
    path_in_tmp(a, sizeof(a), "r07.privA");
    path_in_tmp(b, sizeof(b), "r07.privB");
    CHECK(mkdir(a, 0700) == 0 && mkdir(b, 0700) == 0);
    CHECK_MSG(r07_pair(a, b), "same-named temporaries collided in private directories");
}

// The child runs in workdir; output paths stay relative to the caller.
static void r07_workdir_and_paths(void)
{
    char dir[128], out[128], probe[160], cwd_before[512], cwd_after[512];
    path_in_tmp(dir, sizeof(dir), "r07.work");
    path_in_tmp(out, sizeof(out), "r07.pwd");
    CHECK(mkdir(dir, 0700) == 0);
    CHECK(getcwd(cwd_before, sizeof(cwd_before)) != NULL);
    char *argv[] = { "sh", "-c", "pwd -P; : > _paf.1.0.paf", NULL };
    RunResult r = run_with_timeout_in(argv, dir, out, NULL, 10, 1);
    CHECK_EQ_I(r.status, RUN_OK);
    char want[160], *real = realpath(dir, NULL);
    snprintf(want, sizeof(want), "%s\n", real ? real : dir);
    free(real);
    CHECK_MSG(file_equals(out, want), "child did not run in workdir");
    snprintf(probe, sizeof(probe), "%s/_paf.1.0.paf", dir);
    CHECK_MSG(access(probe, F_OK) == 0, "temporary not created in workdir");
    CHECK(getcwd(cwd_after, sizeof(cwd_after)) != NULL);
    CHECK_MSG(strcmp(cwd_before, cwd_after) == 0, "caller's directory changed");
}

static void r07_missing_workdir(void)
{
    char out[128];
    path_in_tmp(out, sizeof(out), "r07.missing");
    char *argv[] = { "true", NULL };
    RunResult r = run_with_timeout_in(argv, "/nonexistent-dir-r07", out, NULL, 10, 1);
    CHECK_EQ_I(r.status, RUN_EXIT_NONZERO);
    CHECK_EQ_I(r.exit_code, 126);
}

int main(void)
{
    char cmd[128];
    snprintf(tmpdir, sizeof(tmpdir), "/tmp/test_run_cmd.XXXXXX");
    if (mkdtemp(tmpdir) == NULL)
    {
        perror("mkdtemp");
        return 1;
    }
    printf("test_run_cmd\n");
    RUN(r05_ok_captures_streams);
    RUN(r05_nonzero_exit);
    RUN(r05_command_not_found);
    RUN(r05_killed_by_signal);
    RUN(r05_timeout_terminates);
    RUN(r05_timeout_escalates_to_kill);
    RUN(r05_timeout_kills_group);
    RUN(r05_unwritable_output);
    RUN(r05_timeout_env);
    RUN(r07_shared_directory_collides);
    RUN(r07_private_directories_isolate);
    RUN(r07_workdir_and_paths);
    RUN(r07_missing_workdir);
    snprintf(cmd, sizeof(cmd), "rm -rf %s", tmpdir);
    if (system(cmd) != 0)
        fprintf(stderr, "warning: could not remove %s\n", tmpdir);
    return t_report("test_run_cmd");
}
