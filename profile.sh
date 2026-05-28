cargo b --release --bin <pick one>
LD_PRELOAD=$(find /usr/lib -type f -name "libprofiler*") CPUPROFILE=trace.prof <binary here>
pprof --pdf <binary> trace.prof
