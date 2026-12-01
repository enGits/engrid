import sys
import drnum as dn
import numpy as np
import pandas as pd

if len(sys.argv) != 3:
    sys.exit("usage: plot_benchmark.py mesh_size_benchmark_two_pass.csv mesh_size_benchmark_refine.csv")
benchmark_file_1 = sys.argv[1]
benchmark_file_2 = sys.argv[2]
data1 = pd.read_csv(benchmark_file_1)
data2 = pd.read_csv(benchmark_file_2)

#print (data.columns)

polys1  = data1["dual_cells"]
mem1    = data1["peak_rss_MB"]
wtime1  = data1["wall_s"]
cells1  = polys1

polys2  = data2["dual_cells"]
mem2    = data2["peak_rss_MB"]
wtime2  = data2["wall_s"]
cells2  = polys2

plot = dn.Plot(x_label=r"cells [$10^6$]", y_label="wall time [min]", y2_label="memory [GB]")
plot.add(cells1/1e6, wtime1/60, label="wall time (old)", marker="o")
plot.add(cells1/1e6, mem1/1000, label="memory (old)", y_axis=2, marker="o")
plot.add(cells2/1e6, wtime2/60, label="wall time", marker="s")
plot.add(cells2/1e6, mem2/1000, label="memory", y_axis=2, marker="s")

plot.legend = True
plot.render()
