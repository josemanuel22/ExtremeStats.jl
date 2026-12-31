using Random

@testset "Hill estimator" begin
  xs = [1.0, 2.0, 4.0, 8.0]
  @test hillestimator(xs, 2) ≈ 1.5 * log(2)
  @test hillestimator(reverse(xs), 2) ≈ hillestimator(xs, 2)
  @test hillestimator(10 .* xs, 2) ≈ hillestimator(xs, 2)
  @test hillestimator(xs, 1) ≈ log(2)
  @test hillestimator(fill(2.0, 4), 2) == 0
  @test_throws ArgumentError hillestimator(xs, 0)
  @test_throws ArgumentError hillestimator(xs, -1)
  @test_throws ArgumentError hillestimator(xs, 4)
  @test_throws ArgumentError hillestimator([0.0, 1.0], 1)
  @test_throws ArgumentError hillestimator([1.0, Inf], 1)
  @test_throws ArgumentError hillestimator([1.0, NaN], 1)
  rng = StableRNG(42)
  ys = rand(rng, Pareto(2.0, 1.0), 10000)
  @test isapprox(hillestimator(ys, 1000), 0.5; atol=0.08)
end
