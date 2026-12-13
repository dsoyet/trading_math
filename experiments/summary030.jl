include("tables.jl")
rows=table("E030.csv")
ref=table("E013.csv")
@assert length(rows)==25count(z->z.rule=="P001" && z.V>0,ref)
out30=NamedTuple[]
for ((variant,a,m),g) in grouped(r->(r.variant,r.alpha,r.metric),rows)
    ok=filter(r->r.defined>0,g)
    widths=[r.max-r.min for r in ok]
    push!(out30,(;variant,a,m,n=length(g),defined=length(ok),partial=count(r->0<r.defined<r.count,g),
      multi=count(r->r.count>1,g),varies=count(>(0),widths),medianWidth=isempty(ok) ? missing : median(widths),
      maxWidth=isempty(ok) ? missing : maximum(widths),cross=count(r->r.min<0<r.max,ok)))
end
writetable("summary030.csv",out30)
for r in out30
    r.a in (1000,990,900) && r.m in ("holding","payoff","winrate","durationDiff") && println(join(values(r)," "))
end
