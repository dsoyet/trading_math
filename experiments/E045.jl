include("phase3.jl")
include("../src/solve.jl")
include("../src/cost.jl")
include("../src/geometry.jl")
function main(g)
    @assert g in 1:4
    mkpath(phase3)
    p=joinpath(phase3,"E045-$g.csv")
    for i=g:4:24, rho in (.6,-.6), n in (96,768,6144)
        now()<limit3 || return
        x=d023(i,rho,n)
        A=[x[t+j-1] for t=1:n,j=1:3]
        h=nothing
        for alpha in (.9,.95,.99,.999)
            key=join((i,rho,n,alpha),',')
            seen3(p,key) && continue
            isnothing(h) && (h=robust(x,1))
            v=geom_pair(A,h,alpha)
            a,b=v.a,v.b
            wfile="E045-$key.bin" |> s->replace(s,','=>'_')
            atomic(io->write(io,h.q,h.λ,a.q,a.w,b.q,b.w),joinpath(phase3,wfile))
            row=(;i,rho,n,alpha,seed=2310000+i,hash=hash3(x),K=1,c=0,Vlo=h.lower,Vhi=h.upper,
                 status=h.status,baseSeconds=h.seconds,baseErr=h.err,R=h.lower/sum(abs,A[:,2]),
                 plusStatus=a.status,minusStatus=b.status,seconds=a.seconds+b.seconds,
                 maxNetLo=a.lower,maxNetHi=a.upper,minNetLo=-b.upper,minNetHi=-b.lower,
                 netGap=a.upper+b.upper-a.lower-b.lower,slack=min(a.margin,b.margin)+2e-7,
                 diamLo=v.dl,diamHi=v.du,radiusLo=v.radiusL,radiusHi=v.radiusH,wfile)
            checkpoint3(p,row)
        end
        println(i," ",rho," ",n)
    end
end
main(parse(Int,only(ARGS)))
