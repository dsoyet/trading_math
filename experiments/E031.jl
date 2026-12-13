include("human_common.jl")
include("../src/ddcert.jl")
function experiment31(g)
    path=joinpath(dest,"E031-$g.csv")
    lines=isfile(path) ? readlines(path) : ["i,seed,hash,n,risk,status,lo,hi,gap,seconds,violation,tv,exposure,dd,amount"]
    for i=g:4:12
        seed=1810000+i
        r=randn(Xoshiro(seed),4034)
        hash=bytes2hex(sha256(reinterpret(UInt8,r)))
        for n in (63,252,1008,4032), risk in ("free","fraction","amount")
            now()<deadline || return
            key="$i,$seed,$hash,$n,$risk,"
            any(startswith(key),lines) && continue
            x=r[1:n+2]
            a=if risk=="free"
                costlp(x,1,.05)
            else
                d,H=risk=="amount" ? (0.,.5) : (.02,0.)
                ddcheck(x,1,d,-1:1;amount=H,ipm=n>=1008 && !(i==5 && n==4032 && risk=="amount"))
            end
            sec=risk=="free" ? a.seconds : a.sec
            dd=maximum(z.dd for z in replay(x,1,a.q,Rules(),-1:1).reports)
            amt=absdraw(x,1,a.q,-1:1,.05)
            @assert risk=="free" || dd<=.02+1e-8
            @assert a.hi-a.lo<1e-5
            atomic(io->write(io,a.q),joinpath(dest,"E031-$i-$n-$risk.bin"))
            push!(lines,key*join((a.status,a.lo,a.hi,a.hi-a.lo,sec,a.violation,turn(a.q),mean(abs,a.q),dd,amt),','))
            savepoint(path,lines)
            println(now()," ",i," ",n," ",risk," ",sec)
            flush(stdout)
        end
    end
end
experiment31(parse(Int,only(ARGS)))
