include("human_common.jl")
include("../src/ddcert.jl")
function batch(g)
    source=readlines(joinpath(dest,"E010-$g.csv"))[2:end]
    @assert length(source)==648
    p=joinpath(dest,"E014-$g.csv")
    rows=isfile(p) ? readlines(p) : ["id,K,dd,scope,method,status,lo,hi,gap,raw,violation,shrink,seconds,prior_minus_lo"]
    for row in source
        f=split(row,",")
        key=join(f[1:4],',')*","
        any(startswith(key),rows) && continue
        now()<deadline || break
        i=parse(Int,f[1][end-1:end])
        k=parse(Int,f[2])
        dd=parse(Float64,f[3])
        x=d009(g,i).r[11-k:262+k]
        subset=f[4]=="all" ? collect(-k:k) : f[4]=="original" ? [0] : setdiff(-k:k,[parse(Int,f[4][5:end])])
        prior=parse(Float64,f[6])
        useipm=f[1]=="D009-1-10" && k==3 && dd==.02 && f[4]=="all"
        a=ddcheck(x,k,dd,subset;ipm=useipm)
        elapsed=a.sec
        if !useipm && a.hi-a.lo>1e-6
            a=ddcheck(x,k,dd,subset;ipm=true)
            useipm=true
            elapsed+=a.sec
        end
        push!(rows,key*join((useipm ? "ipm" : "default",a.status,a.lo,a.hi,a.hi-a.lo,a.raw,
          a.violation,a.shrink,elapsed,prior-a.lo),','))
        savepoint(p,rows)
        if length(rows)%100==1
            println(now()," ",length(rows)-1," ",a.hi-a.lo)
            flush(stdout)
        end
    end
end
batch(parse(Int,only(ARGS)))
