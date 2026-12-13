include("tables.jl")
function main()
    rows=vcat([table("E026-$d.csv") for d in (1,3,4)]...)
    @assert length(rows)==1200
    @assert all(x->x.minlo<=x.minhi+1e-6 && x.maxlo<=x.maxhi+1e-6 && x.shortfall<=1e-7,rows)
    println("bound widths, feasible gap and shortfall ",(maximum(x.minhi-x.minlo for x in rows),
            maximum(x.maxhi-x.maxlo for x in rows),maximum(x.maxhi-x.maxwitness for x in rows),maximum(x.shortfall for x in rows)))
    groups=map(grouped(x->(x.rho,x.alpha),rows)) do ((rho,alpha),rs)
        u=2acos(rho)/π
        width=2sqrt(2/π)*sqrt(1-alpha)
        m=mean(x.minhi/10000 for x in rs)
        M=mean(x.maxlo/10000 for x in rs)
        (;rho,alpha,N=length(rs),center=u,predhalfwidth=width,mean_min=m,mean_maxlo=M,halfwidth=(M-m)/2,
          ratio=(M-m)/(2width))
    end
    writetable("E026-groups.csv",groups)
    for g in groups
        g.rho in (-.8,0.,.8) && println((g.rho,g.alpha,g.mean_min,g.mean_maxlo,g.ratio))
    end
end
main()
