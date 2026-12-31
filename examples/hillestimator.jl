# Run from the repository root:
# julia --project=. examples/hillestimator.jl
using ExtremeStats
using Distributions
using Random

rng = MersenneTwister(42)
n = 100_000
ks = [100, 250, 500, 1000, 2000, 5000]

# All three distributions have a right-tail index of 1/3.
# For Student t, use the original sample, not absolute values.
models = [
  ("Pareto", Pareto(3.0, 1.0), 1 / 3),
  ("Frechet", Frechet(3.0, 1.0), 1 / 3),
  ("Student t", TDist(3.0), 1 / 3)
]

println("distribution,k,estimate,true_index,absolute_error")
for (name, dist, gamma) in models
  xs = rand(rng, dist, n)
  for k in ks
    estimate = hillestimator(xs, k)
    println(join((name, k, estimate, gamma, abs(estimate - gamma)), ","))
  end
end
