include("human_common.jl")
include("../src/ddcert.jl")
function main(g)
    risk=split.(readlines(joinpath(dest,"E014-$g.csv"))[2:end],',')
    base=split.(readlines(joinpath(dest,"E006-$g.csv"))[2:end],',')
    file=joinpath(dest,"E021-$g.csv")
    header="id,scope,alpha,noRiskTV,noRiskTVupper,discountLo,discountHi,discountGap,discountViolation,discountSec,floorL,floorH,method,status,lo,hi,gap,margin,violation,sec,forced"
    rows=isfile(file) ? readlines(file) : [header]
    for i=1:24
        a=d009(g,i)
        x=a.r[8:265]
        b=only(filter(t->t[1]==a.id && t[6:8]==["3","0.05","net"],base))
        z=costlp(x,3,.04999)
        cap=(z.hi-parse(Float64,b[10]))/(.05-.04999)
        tv=parse(Float64,b[15])
        @assert cap+1e-5>=tv
        for scope in ("original","all")
            v=only(filter(t->t[1]==a.id && t[2:4]==["3","0.01",scope],risk))
            lo,hi=parse.(Float64,v[7:8])
            js=scope=="original" ? [0] : collect(-3:3)
            for alpha in (.999,.99,.95,.9)
                key="$(a.id),$scope,$alpha,"
                any(startswith(key),rows) && continue
                now()<deadline || return
                pair=(alpha*lo,alpha*max(lo,hi)+1e-6)
                ipm=false
                c=try
                    ddcheck(x,3,.01,js;floorpair=pair)
                catch err
                    println("Retry ",key," ",typeof(err))
                    ipm=true
                    ddcheck(x,3,.01,js;floorpair=pair,ipm=true)
                end
                if !ipm && (c.margin< -9e-7 || c.hi-c.lo>.001)
                    ipm=true
                    c=ddcheck(x,3,.01,js;floorpair=pair,ipm=true)
                end
                @assert c.lo<=c.hi+1e-7 && c.margin>=-9.99e-7 && c.violation<1e-8 (key,c.lo,c.hi,c.margin)
                push!(rows,key*join((tv,cap,z.lo,z.hi,z.gap,z.violation,z.seconds,pair...,ipm ? "ipm" : "default",
                    c.status,c.lo,c.hi,c.hi-c.lo,c.margin+1e-6,c.violation,c.sec,Int(c.lo>cap+1e-4)),','))
                savepoint(file,rows)
            end
        end
        println(now()," ",a.id)
        flush(stdout)
    end
end
main(parse(Int,only(ARGS)))
