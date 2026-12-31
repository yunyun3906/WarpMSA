// SPDX-License-Identifier: GPL-3.0-only
// Small clean Linux launcher. Avoid the RSS floor from forking a Python
// process that owns the whole input archive. Logs are prepared before timing.
#include <sys/wait.h>
#include <sys/resource.h>
#include <unistd.h>
#include <cerrno>
#include <chrono>
#include <cstdio>
int main(int argc,char** argv){
 if(argc<2)return 114;
 using clock=std::chrono::steady_clock;
 auto start=clock::now();
 pid_t pid=fork(); if(pid<0)return 115;
 if(!pid){execv(argv[1],argv+1);_exit(116);}
 int status=0;rusage u{};
 while(wait4(pid,&status,0,&u)<0)if(errno!=EINTR)return 117;
 auto elapsed=std::chrono::duration<double>(clock::now()-start).count();
 FILE* file=fopen("measurement.tsv","wx");if(!file)return 118;
 fprintf(file,"%.12g\t%ld\t%.12g\n",elapsed,u.ru_maxrss,
   double(u.ru_utime.tv_sec+u.ru_stime.tv_sec)+(u.ru_utime.tv_usec+u.ru_stime.tv_usec)*1e-6);
 if(fclose(file))return 119;
 return WIFEXITED(status)?WEXITSTATUS(status):128+WTERMSIG(status);
}
