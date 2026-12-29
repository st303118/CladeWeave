// Launch one ParaFly command per OpenMP worker. On macOS, concurrent
// system() calls can serialize. Keep the shell and raw wait status.
#pragma once
#include <cerrno>
#include <crt_externs.h>
#include <spawn.h>
#include <sys/wait.h>

static int cladeweave_run(const char* command) {
    char sh[] = "sh";
    char option[] = "-c";
    char* args[] = {sh, option, const_cast<char*>(command), nullptr};
    pid_t pid;
    int error = posix_spawn(&pid, "/bin/sh", nullptr, nullptr, args, *_NSGetEnviron());
    if (error != 0) {
        errno = error;
        return -1;
    }
    int status = 0;
    pid_t result;
    do {
        result = waitpid(pid, &status, 0);
    } while (result == -1 && errno == EINTR);
    return result == pid ? status : -1;
}
