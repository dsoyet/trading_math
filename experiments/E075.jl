include("phase3.jl")
include("read3.jl")
function logZ75(x,c,beta)
    best1=best2=-c
    a=b=0.
    function adjust(u,v,A,B)
        h=max(u,v)
        l=A+beta*(u-h)
        r=B+beta*(v-h)
        max(l,r)+log1p(exp(-abs(l-r)))
    end
    for g in x
        a,b=adjust(best1,best2-2c,a,b),adjust(best1-2c,best2,a,b)
        best1,best2=max(best1,best2-2c)+g,max(best1-2c,best2)-g
    end
    adjust(best1,best2,a,b)
end
function gap75(x,c)
    n=length(x)
    L=zeros(n)
    for t=2:n
        L[t]=clamp(L[t-1]+x[t-1],-c,c)
    end
    R=0.
    dist=fill(Inf,n)
    for t=n:-1:1
        dist[t]=2abs(x[t]+L[t]+R)
        R=clamp(R+x[t],-c,c)
    end
    prev=0
    gaps=Tuple{Float64,Int}[]
    for t=1:n
        abs(x[t])>2c+.125 || continue
        if 0<prev<t-1
            d=view(dist,prev+1:t-1)
            g=minimum(d)
            l=count(y->abs(y-g)<1e-10,d)
            push!(gaps,(g,l))
        end
        prev=t
    end
    gaps
end
function run75()
    rs=NamedTuple[]
    for i=1:64
        z=randn(Xoshiro(3910000+i),262144)
        for rho in (-.6,0.,.6)
            x=copy(z)
            for t=2:length(x)
                x[t]=rho*x[t-1]+sqrt(1-rho^2)*z[t]
            end
            for c in (0.,.5)
                now()<limit3 || return
                gaps=gap75(x,c)
                for beta in (64,256)
                    h=1/beta
                    small=[l for (g,l) in gaps if g<=h]
                    A=length(small)/length(x)/h
                    chi=2sum(abs2,small)/length(x)/h
                    thermal=beta*logZ75(x,c,beta)/length(x)/(pi^2/12)
                    push!(rs,(;i,rho,c,beta,A,chi,thermal,long=count(>(1),small)))
                end
            end
        end
    end
    write3("E075.csv",rs)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run75()
