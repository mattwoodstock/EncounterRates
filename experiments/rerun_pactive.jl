# Recompute capture probability per active chase for runs in which predators can rest.
#
#   julia -t auto --project=EncounterABM experiments/rerun_pactive.jl [dry] names...
#
# A predator that rests (after giving up a chase, burst_z < Inf, or after a missed strike,
# rest_miss > 0) still opens an "episode" whenever prey pass within R, so p_capture =
# successes / episodes counts these passing prey as failed chases. The model now also counts
# active chases (episodes with at least one step of pursuit), giving p_capture_active. This
# script reruns only the affected settings of each experiment with the original seeds; the
# model's behavior is unchanged, so captures must match the original files exactly.
# Output: results/pactive/<name>.csv.

src = read(joinpath(@__DIR__, "run_experiments.jl"), String)
src = src[1:findfirst("\nnames = isempty(ARGS)", src)[1]]
include_string(Main, src, joinpath(@__DIR__, "run_experiments.jl"))

const DRY = !isempty(ARGS) && ARGS[1] == "dry"
const PDIR = joinpath(OUT, "pactive"); mkpath(PDIR)
affected(p) = p.pursuit && (isfinite(p.burst_z) || p.rest_miss > 0)
const COUNTS = Dict{String,Int}()
# unaffected runs get a row of NaNs so that experiments that post-process rows still work
const PLACEHOLDER = merge(map(x -> x isa Real ? NaN : x,
                              summary_row(simulate(Params(NZ = 1, NP = 2, T_burn = 0.0, T_meas = 0.1)))),
                          (skip = true,))

function run_batch(ps::Vector{Params}; tag = "")
    idx = findall(affected, ps)
    COUNTS[tag] = get(COUNTS, tag, 0) + length(idx)
    rows = Vector{Any}([merge((run_id = k,), PLACEHOLDER) for k in eachindex(ps)])
    DRY && return rows, nothing
    done = Atomic{Int}(0); t0 = time()
    o = idx[sortperm([ps[k].T_meas * ps[k].NZ * ps[k].NP for k in idx]; rev = true)]
    ch = Channel{Int}(length(o)); foreach(k -> put!(ch, k), o); close(ch)
    @sync for _ in 1:nthreads(); Threads.@spawn for k in ch
        rows[k] = merge((run_id = k,), summary_row(simulate(ps[k])))
        c = atomic_add!(done, 1) + 1
        c % max(1, length(o) ÷ 10) == 0 &&
            (@printf("  [%s] %d/%d runs (%.0f s)\n", tag, c, length(o), time() - t0); flush(stdout))
    end; end
    return rows, nothing
end

function save(name, rows, grs = nothing)
    keep = [r for r in rows if !haskey(r, :skip)]
    DRY && return
    isempty(keep) && return
    write_csv(joinpath(PDIR, "$name.csv"), keep)
    println("wrote results/pactive/$name.csv ($(length(keep)) runs)"); flush(stdout)
end

for n in ARGS[(DRY ? 2 : 1):end]
    t = @elapsed EXPERIMENTS[n]()
    @printf("%s: %d affected runs, %.1f s\n", n, sum(values(COUNTS); init = 0), t); flush(stdout)
    empty!(COUNTS)
end
