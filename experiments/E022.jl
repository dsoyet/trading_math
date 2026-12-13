include("human_common.jl")
include("../src/ddcert.jl")
function validate(g)
    path=joinpath(dest,"E022-$g.csv")
    hdr="id,rho,seed,sha256,scope,baseL,baseH,baseV,baseSec,cheapL,cheapH,cheapV,cheapSec,tvBase,tvCap,riskL,riskH,riskV,riskSec,alpha,tvMinL,tvMinH,margin,violation,tvSec,solver,status,forced,avoided"
    rows=isfile(path) ? readlines(path) : [hdr]
    rho=(-.8,-.4,0.,.4,.8)[g]
    alpha=.99
    for i=1:24
        id="D015-$g-"*lpad(i,2,'0')
        count(startswith("$id,"),rows)==2 && continue
        seed=1510000+100g+i
        r=randn(Xoshiro(seed),272)
        for t=2:length(r)
            r[t]=rho*r[t-1]+sqrt(1-rho^2)*r[t]
        end
        hash=bytes2hex(sha256(reinterpret(UInt8,r)))
        x=r[8:265]./mean(abs,r[11:262])
        y=costlp(x,3,.05)
        z=costlp(x,3,.04999)
        tv=turn(y.q)
        cap=(z.hi-y.lo)/(.05-.04999)
        @assert cap>=tv-1e-4
        for scope in ("original","all")
            now()<deadline || return
            key="$id,$rho,$seed,$hash,$scope,"
            any(startswith(key),rows) && continue
            js=scope=="original" ? [0] : collect(-3:3)
            result=nothing
            for ipm in (false,true)
                try
                    a=ddcheck(x,3,.01,js;ipm)
                    @assert a.hi-a.lo<1e-5 && a.lo>0
                    pair=(alpha*a.lo,alpha*max(a.hi,a.lo)+1e-6)
                    f=ddcheck(x,3,.01,js;floorpair=pair,ipm)
                    @assert f.hi>=f.lo-1e-7 && f.hi-f.lo<.001 && f.margin>=-9.99e-7 && f.violation<1e-8
                    result=(a,f,ipm)
                    break
                catch err
                    println("retry ",key," ",typeof(err))
                    ipm && rethrow()
                end
            end
            a,f,ipm=result
            push!(rows,key*join((y.lo,y.hi,y.violation,y.seconds,z.lo,z.hi,z.violation,z.seconds,tv,cap,
                a.lo,a.hi,a.violation,a.sec,alpha,f.lo,f.hi,f.margin+1e-6,f.violation,f.sec,
                ipm ? "ipm" : "default",f.status,Int(f.lo>cap+1e-4),Int(f.hi<=tv-1e-4)),','))
            savepoint(path,rows)
        end
        println(now()," ",id)
        flush(stdout)
    end
end
validate(parse(Int,only(ARGS)))
