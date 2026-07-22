import collections
import time

class Timers:
    def __init__(self):
        self.times = dict()
        self.totals = collections.defaultdict(int)

    def ctx(self, bin: str):
        return TimersCtx(self, bin)

    def __getitem__(self, bin: str):
        return self.totals[bin]

class TimersCtx:
    def __init__(self, timers: Timers, bin: str):
        self.timers = timers
        self.bin = bin
        self.start = None

    def __enter__(self):
        self.timers.begin(self.bin)
        self.start = time.perf_counter_ns() // 1000

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.timers[self.bin] += time.perf_counter_ns() // 1000 - self.start