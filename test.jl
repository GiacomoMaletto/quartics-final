include("main.jl")

using Combinatorics: combinations
using Random: shuffle!

# chatGPT
function maximal_by_inclusion(vs::Vector{<:AbstractVector})
    s = Set.(vs)                 # treat each inner vector as a set
    keep = trues(length(s))

    for i in eachindex(s), j in eachindex(s)
        i == j && continue
        if s[i] <= s[j]           # strict subset
            keep[i] = false
            break
        end
    end

    return vs[keep]
end

function bezout_edge_conic(nwt, D)
    cc = groundcc(nwt)
    nE = length(cc.E)
    k = length(D)
    @assert(k == cc.k)

    d_new = 2
    gw_new = 5 - 1

    # withFloating = Int[]
    # for (g, T) in nwt.T
    #     # assuming T is of the form [1,0,1,0,...]
    #     append!(withFloating, fill(g, div(length(T), 2)))
    # end

    # fchoices = Tuple{Vector{Int},Int}[]
    # for nfl in min(length(withFloating), gw_new, div(D[end], 2)):(-1):1
    #     combWithFloating = sort(
    #         unique.(multiset_combinations(withFloating, nfl)) |> maximal_by_inclusion,
    #         by=length,
    #         rev=true)
    #     for chosenWith in combWithFloating
    #         push!(fchoices, (chosenWith, nfl))
    #     end
    # end

    # println(fchoices)

    echoices = collect(combinations(eachindex(cc.E), gw_new))
    removed_echoices = []
    for ech in echoices
        is = [cc.E[e].i for e in ech if cc.E[e].i <= 3]
        if !all(values(counter(is)) .<= 2)
            push!(removed_echoices, ech)
        end
    end
    setdiff!(echoices, removed_echoices)
    shuffle!(echoices)

    println("STEP 0 DONE")

    # println(length(echoices))

    ns, nfs = all_n(cc, [1, 1, 1, 3 - 1], d_new; return_nf=true)

    println("STEP 1 DONE")

    count = 0

    for (n, nf) in zip(ns, nfs)
        selected_echoices = [ech for ech in echoices if all([n[e] > 0 for e in ech])]
        if !isempty(selected_echoices) && nf[10] > 0
            for W in product1d([all_dyck_words(div(nf[f], 2)) for f in eachindex(cc.F)]...)
                nwt_new = NWT(cc, n, [W...], [])

                @assert(is_bezout_basic(nwt_new, [D; d_new]))
                ct, _ = curve_type(nwt_new)
                if !(ct in curve_type_list[d_new])
                    continue
                end
                if !(is_bezout_order_zero(nwt_new, [D; d_new]))
                    continue
                end

                if [15, 16, 18, 20] in selected_echoices
                    println(nwt_new)
                end

                setdiff!(echoices, selected_echoices)
                if isempty(echoices)
                    return true
                end
                break
            end
        end

        count += 1
        if count % 10000 == 0
            println(length(echoices))
        end
    end

    return echoices
end