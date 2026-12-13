# Read-only cross-check of the main reported counts. Specific replay scripts
# additionally validate the holdings, feasible sets and optimization bounds.
include("tables.jl")
function audit()
    a=table("E005/audit.csv")
    @assert length(Set((r.id,r.K) for r in a))==length(a)==3000
    @assert maximum(r.q_violation for r in a)<1e-7
    e=table("E017.csv")
    @assert count(r->r.K>0 && r.winT>r.lossT,e)==2400
    @assert count(r->isequal(r.top80,1.),e)==18
    @assert length(table("E016.csv"))==1800 && length(table("E024.csv"))==1200
    h=filter(r->r.scope=="all",table("E015-combined.csv"))
    @assert length(h)==10 && all(r->r.gap>1e-6,h)
    @assert abs(mean(r.minloss for r in h)-.01068)<1e-5
    @assert abs(mean(r.maxloss for r in h)-.04084)<1e-5
    pairs=table("E022-pairs.csv")
    @assert length(pairs)==120 && sum(r.original for r in pairs)==39 && sum(r.all for r in pairs)==0
    rules=table("E029-bounds.csv")
    @assert length(rules)==216 && all(r->abs(max(r.yl,r.nl)-r.V)<1e-6 && r.costHi-r.costLo<1e-6,rules)
    @assert count(r->r.d=="D1" && r.rule in ("P006","P006L") && r.a99=="noOnly",rules)==24
    for r in rules, f in (r.yq,r.nq)
        f=="none" || @assert filesize(joinpath(phase,f))==63*8
    end
    t=only(filter(r->r.rho==0 && r.fee==.05,table("summary034.csv")))
    @assert (t.entryWorse,t.exitWorse,t.tie)==(317,6,189)
    acts=table("E038-partition.csv")
    @assert length(acts)==48 && all(r->r.act<1-1e-6 && abs(max(r.quiet,r.breach)-1)<1e-6,acts)
    @assert count(r->r.costShort>.0100001,table("E041-contrast.csv"))==36
    z=table("E044-paired.csv")
    @assert length(z)==160 && all(r->r.lo<=r.upper+1e-6,z)
    for (a,pos,neg) in ((1.,0,160),(.999,0,69),(.99,45,0),(.95,154,0),(.9,160,0))
        @assert count(r->r.lo>=a*r.Vhi+1e-6,z)==pos
        @assert count(r->r.upper<a*r.Vlo-1e-6,z)==neg
    end
    report=read(joinpath(root,"REPORT_PHASE2.md"),String)
    for link in eachmatch(r"\]\(([^)]+)\)",report)
        @assert ispath(joinpath(root,link.captures[1]))
    end
    println("PASS: E005, E015, E017, E022, E029, E034, E038, E041, E044 and report links.")
end
audit()
