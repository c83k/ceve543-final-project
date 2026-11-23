# Turing.jl HMM tutorial, worked through block by block.
# Source: https://turinglang.org/docs/tutorials/hidden-markov-models/ (docs v0.49)
#
# Each "##" line starts a code cell. In VS Code, put the cursor inside a
# block and press Alt+Enter to run just that block. Run them in order.

## ---------------------------------------------------------------
## Block 1: setup (run this first, every time Julia restarts)
## ---------------------------------------------------------------

# Use this project's own package environment (the Project.toml one
# folder up from this script), not the global one.
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

# Fix: FlexiChains 0.6 breaks with OrderedCollections 2.x (sample() ends with
# "MethodError: no method matching OrderedDict..."), so require 1.x.
# Runs only the first time; after that the pin is saved in Project.toml.
# Needs a fresh Julia session (before any `using` below) to take effect.
if !haskey(Pkg.project().dependencies, "OrderedCollections")
    Pkg.add(name="OrderedCollections", version="1")
    Pkg.compat("OrderedCollections", "1")
end

Pkg.instantiate()   # installs anything listed in Project.toml but missing; fast if all present

# Load libraries.
using Turing             # Bayesian models: @model, sample(...)
using StatsPlots         # plotting, incl. distributions and chains
using Random             # random seed
using Bijectors          # constrained <-> unconstrained parameter maps
using HiddenMarkovModels # fast HMM forward algorithm (tutorial part 2)
using FillArrays         # memory-light arrays (e.g. Fill(x, n)) (part 2)
using LogExpFunctions    # numerically safe log/exp helpers (part 2)
using FlexiChains        # the chain object that sample() returns

# Set a random seed so results are the same every run.
Random.seed!(12345678);

## ---------------------------------------------------------------
## Block 2: toy data (30 time steps, 3 states) and a plot of it
## Creates: y, N, K
## ---------------------------------------------------------------

# Define the emission parameter.
y = [fill(1.0, 6)..., fill(2.0, 6)..., fill(3.0, 7)...,
  fill(2.0, 4)..., fill(1.0, 7)...]
N = length(y);
K = 3;

# Plot the data we just made.
plot(y; xlim=(0, 30), ylim=(-1, 5), size=(500, 250), legend = false)
scatter!(y, color = :blue; xlim=(0, 30), ylim=(-1, 5), size=(500, 250), legend = false)

## ---------------------------------------------------------------
## Block 3: the HMM written as a Turing model
## Creates: BayesHmm (a model recipe; nothing is fitted yet)
## ---------------------------------------------------------------

# Turing model definition.
@model function BayesHmm(y, K)
    # Get observation length.
    N = length(y)

    # State sequence.
    s = zeros(Int, N)

    # Emission matrix.
    m = Vector(undef, K)

    # Transition matrix.
    T = Vector{Vector}(undef, K)

    # Assign distributions to each element
    # of the transition matrix and the
    # emission matrix.
    for i in 1:K
        T[i] ~ Dirichlet(ones(K) / K)
        m[i] ~ Normal(i, 0.5)
    end

    # Observe each point of the input.
    s[1] ~ Categorical(K)
    y[1] ~ Normal(m[s[1]], 0.1)

    for i in 2:N
        s[i] ~ Categorical(vec(T[s[i - 1]]))
        y[i] ~ Normal(m[s[i]], 0.1)
    end
end;

## ---------------------------------------------------------------
## Block 4: run the sampler (HMC for m and T, Particle Gibbs for s)
## Creates: chn (the posterior draws). Takes a few minutes at 1000.
## Tutorial uses 1000 iterations; 100 is a quick test.
## ---------------------------------------------------------------

# Sampler
g = Gibbs((:m, :T) => HMC(0.01, 50), :s => PG(120))
chn = sample(BayesHmm(y, 3), g, 100)

## ---------------------------------------------------------------
## Block 5: pull m and s out of the chain as tables
## Creates: m_set (iterations x K), s_set (iterations x N)
## ---------------------------------------------------------------

# Extract our m and s parameters from the chain.
m_set = chn[@varname(m), chain=1, stack=true]
s_set = chn[@varname(s), chain=1, stack=true]

## ---------------------------------------------------------------
## Block 6: animation of each posterior sample vs. the true data
## Creates: animation (a .gif)
## ---------------------------------------------------------------

# Iterate through the MCMC samples and make an animation.
Niters = size(m_set, 1)

animation = @gif for i in 1:Niters
    m = m_set[i, :]
    s = s_set[i, :]
    emissions = m[s]

    p = plot(
        y;
        chn=:red,
        size=(500, 250),
        xlabel="Time",
        ylabel="State",
        legend=:topright,
        label="True data",
        xlim=(0, 30),
        ylim=(-1, 5),
    )
    plot!(emissions; color=:blue, label="Sample $i")
end every 3

## ---------------------------------------------------------------
## Block 7: convergence check on the persistence probabilities
## (diagonal of T = chance of staying in the same state next step)
## Needs: chn (Block 4)
## ---------------------------------------------------------------

# Index the chain with the persistence probabilities.
subchain = chn[[@varname(T[1][1]), @varname(T[2][2]), @varname(T[3][3])]]

plot(subchain; seriestype=:traceplot, title="Persistence Probability", legend=false)

## ===============================================================
## PART 2: Efficient inference with the forward algorithm
## (the version to adapt for the 10-station Ceara rainfall HMM)
## ===============================================================

## ---------------------------------------------------------------
## Block 8: same HMM, but the hidden states s are summed out with the
## forward algorithm (HiddenMarkovModels.jl), so NUTS can sample m and T.
## Creates: BayesHmm2, chn2. Needs: y (Block 2)
## ---------------------------------------------------------------

using HiddenMarkovModels
using FillArrays
using LinearAlgebra
using LogExpFunctions


@model function BayesHmm2(y, K)
    m ~ Bijectors.ordered(MvNormal([1.0, 2.0, 3.0], 0.5I))
    T ~ filldist(Dirichlet(fill(1/K, K)), K)

    hmm = HMM(softmax(ones(K)), copy(T'), [Normal(m[i], 0.1) for i in 1:K])
    @addlogprob! logdensityof(hmm, y)
end

chn2 = sample(BayesHmm2(y, 3), NUTS(), 1000)

## ---------------------------------------------------------------
## Block 9: compare the m traces from Part 1 (Gibbs) and Part 2 (NUTS)
## Needs: chn (Block 4), chn2 (Block 8)
## ---------------------------------------------------------------

plot(chn[@varname(m[1])], label = "m[1], Model 1, Gibbs", color = :lightblue)
plot!(chn2[@varname(m[1])], label = "m[1], Model 2, NUTS", color = :blue)
plot!(chn[@varname(m[2])], label = "m[2], Model 1, Gibbs", color = :pink)
plot!(chn2[@varname(m[2])], label = "m[2], Model 2, NUTS", color = :red)
plot!(chn[@varname(m[3])], label = "m[3], Model 1, Gibbs", color = :yellow)
plot!(chn2[@varname(m[3])], label = "m[3], Model 2, NUTS", color = :orange)

## ---------------------------------------------------------------
## Block 10: recover the most likely state sequence (Viterbi) for
## each posterior draw, saved as a generated quantity s.
## Creates: BayesHmmRecover, chn_recover. Needs: y (Block 2)
## ---------------------------------------------------------------

@model function BayesHmmRecover(y, K, IncludeGenerated = false)
    m ~ Bijectors.ordered(MvNormal([1.0, 2.0, 3.0], 0.5I))
    T ~ filldist(Dirichlet(fill(1/K, K)), K)

    hmm = HMM(softmax(ones(K)), copy(T'), [Normal(m[i], 0.1) for i in 1:K])
    @addlogprob! logdensityof(hmm, y)

    # Conditional generation of the hidden states.
    if IncludeGenerated
        seq, _ = viterbi(hmm, y)
        s := [m[s] for s in seq]
    end
end

chn_recover = sample(BayesHmmRecover(y, 3, true), NUTS(), 1000)

## ---------------------------------------------------------------
## Block 11: plot 100 random recovered trajectories over the data
## Needs: chn_recover (Block 10). Draws 100 iterations without
## replacement, so chn_recover must have at least 100 iterations.
## ---------------------------------------------------------------

import FlexiChains

Niters = FlexiChains.niters(chn_recover)
p = plot(xlim=(0, 30), ylim=(-1, 5), size=(500, 250))
idxs = sample(1:Niters, 100; replace=false)

# CHANGED from tutorial: indexing one iteration with
# chn_recover[@varname(s), iter=i, chain=1] returned a 0-dim array with our
# FlexiChains version, and plot! failed (MethodError: expand_extrema!).
# Instead, stack all draws into a table (rows = iterations, cols = time steps),
# the same way Block 5 does, and plot row i.
# Array(...) strips the DimArray labels and keeps a plain matrix of numbers;
# plotting a labeled DimArray row failed with "no method matching order(::OneTo)".
s_recover = Array(chn_recover[@varname(s), chain=1, stack=true])
for i in idxs
    plot!(
        s_recover[i, :],
        color = :grey, opacity = 0.1, legend = :false
    )
end
scatter!(y, color = :blue)



