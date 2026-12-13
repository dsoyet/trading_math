include("tables.jl")
rows31=[r for g=1:4 for r in table("E031-$g.csv")]
@assert length(rows31)==144 && all(a->a.status=="OPTIMAL" && abs(a.gap)<1e-5 && a.violation<1e-7,rows31)
for a in rows31
    n=Int(a.n); i=Int(a.i)
    r=randn(Xoshiro(Int(a.seed)),4034)
    @assert bytes2hex(sha256(reinterpret(UInt8,r)))==a.hash
    q=read!(joinpath(phase,"E031-$i-$n-$(a.risk).bin"),zeros(n))
    pnl=Float64[]
    for j=1:3
        f=.05 .* abs.(diff([0.;q;0.]))
        eq=25 .+ cumsum([0.;vec(permutedims(hcat(-f[1:n],q.*r[j:j+n-1])));-f[end]])
        peak=accumulate(max,eq)
        @assert a.risk=="free" || minimum(eq.-.98 .* peak)>-1e-7
        @assert a.risk!="amount" || maximum(peak.-eq)<.5000001
        push!(pnl,last(eq)-25)
    end
    @assert abs(minimum(pnl)-a.lo)<1e-7 && maximum(abs,q)<=1
end
base31=Dict((a.i,a.n)=>a for a in rows31 if a.risk=="free")
out31=NamedTuple[]
for ((n,risk),g) in grouped(a->(a.n,a.risk),rows31)
    losses=[1-a.lo/base31[a.i,n].lo for a in g]
    push!(out31,(;n,risk,meanLoss=mean(losses),medianLoss=median(losses),minLoss=minimum(losses),maxLoss=maximum(losses),
            avgTV=mean(a.tv/n for a in g),avgExposure=mean(a.exposure for a in g),avgDD=mean(a.dd for a in g),avgAmount=mean(a.amount for a in g)))
end
writetable("summary031.csv",out31)
println(maximum(abs(a.gap) for a in rows31))
