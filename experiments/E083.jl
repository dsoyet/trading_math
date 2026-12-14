include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketaccount.jl")
include("../src/ticketfrontier.jl")
function d053(i,side)
    rng=Xoshiro(5310000+i)
    x=rand(rng,1:3,66)
    s=rand(rng,(-1,1))
    for k=1:66
        k>1 && rand(rng,1:4)==1 && (s=-s)
        x[k]*=s*(iseven(k) ? side : 1)
    end
    x
end
function case83(i,side,kind)
    ts=edges83(d053(i,side),kind)
    rows=NamedTuple[]
    for g=0:1,H=0:3
        net=setup83(ts,kind,g,H)
        for L=0:2,D=0:2
            V,traded,word=best83(net,L,D)
            z=V==0 ? Range83(0,0,0,0,0,0,0) : near83(net,L,D,V)
            push!(rows,(;i,side,kind,g,H,L,D,lower=V,upper=V,status="EXACT",traded=Int(traded),
                word,count=z.count,minN=z.minN,maxN=z.maxN,minA=z.minA,maxA=z.maxA,minDD=z.minDD,maxDD=z.maxDD))
        end
    end
    rows
end
function run83()
    path=joinpath(phase3,"E083.csv")
    for i=1:24,side in (-1,1),kind in (:joint,:independent)
        now()<limit3 || return
        seen3(path,"$i,$side,$kind,1,3,2,2") && continue
        rows=case83(i,side,kind)
        atomic(path) do io
            isfile(path) ? write(io,read(path)) : println(io,join(keys(first(rows)),','))
            for r in rows
                println(io,join(values(r),','))
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run83()
