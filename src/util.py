import collections
import time

class Timers:
    def __init__(self):
        self.times = dict()
        self.totals = collections.defaultdict(int)

    def begin(self, bin: str):
        self.times[bin] = time.perf_counter() // 1000

    def end(self, bin: str):
        self.totals[bin] += time.perf_counter() // 1000 - self.times[bin]

    def ctx(self, bin: str):
        return TimersCtx(self, bin)

    def __getitem__(self, bin: str):
        return self.totals[bin]

class TimersCtx:
    def __init__(self, timers: Timers, bin: str):
        self.timers = timers
        self.bin = bin

    def __enter__(self):
        self.timers.begin(self.bin)

    def __exit__(self, exc_type, exc_val, exc_tb):
        self.timers.end(self.bin)