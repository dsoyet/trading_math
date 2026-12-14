include("phase3.jl")
include("read3.jl")
include("../src/ticketclock.jl")
include("../src/ticketcount.jl")
function width59(ts,entry)
    widths=Int[]
    for (_,grp) in groups3(t->(entry ? t.b : t.a,t.side),ts)
        v=maximum(t->t.low,grp)
        v>0 && push!(widths,count(t->10t.low>=9v,grp))
    end
    isempty(widths) ? missing : mean(widths)
end
function run59()
    rows=NamedTuple[]
    E58=Dict((z.i,z.side,z.kind,z.h)=>z for z in rows3("E058.csv") if z.goal=="worst")
    for batch in (0,1,2),i=1:(batch==2 ? 96 : 24)
        seed=(batch==2 ? 3710000 : 3610000)+i
        scale=batch==0 ? 1 : 2^20
        z=randn(Xoshiro(seed),26)
        for j=2:26
            z[j]=.6z[j-1]+.8z[j]
        end
        for side in (-1,1),kind in (:joint,:independent)
            now()<limit3 || return
            x=round.(Int,(8scale).*z)
            x[2:2:end].*=side
            B=ticketbook(x,1,timing(1,kind),scale/2)
            elapsed=@elapsed begin
                a=ticketcounts(B,[t.low for t in B.tickets])
                v=a.V
                pos=a.hits(1)
                counts=[v>0 ? a.hits(cld(v*f,1000)) : 0 for f in (900,950,990,999,1000)]
                abs1=a.hits(v-scale)
                abs4=a.hits(v-4scale)
            end
            sol=ticketsolve(B)
            @assert sol.v==v
            if batch==0
                for (j,f) in enumerate((900,950,990,999,1000))
                    r=E58[(i,side,string(kind),f)]
                    @assert (r.V,r.allplans,r.positive,r.count)==(v,a.total,pos,counts[j])
                end
            end
            push!(rows,(;batch,i,side,kind,seed,scale,sha=hash3(Float64.(x)),v,total=a.total,pos,
                h90=counts[1],h95=counts[2],h99=counts[3],h999=counts[4],exact=counts[5],abs1,abs4,
                entry=width59(B.tickets,true),exit=width59(B.tickets,false),elapsed))
        end
    end
    write3("E059.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run59()
