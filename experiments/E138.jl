include("phase3.jl")
include("read3.jl")
function brute138(p,f,M)
    u=zeros(BigInt,length(p))
    A=big(0)
    for i=1:M,j=M+2:2M+1
        a=e=h=big(0)
        for t in eachindex(p)
            t==i && (e-=f)
            i<t<=j && (e+=p[t]-p[t-1])
            h=max(e,h)
            a+=h-e
            u[t]=max(u[t],h-e)
        end
        A=max(A,a)
    end
    A,sum(u)
end
function case138(M,charge,tail)
    b=ceil(Int,log(M))
    dips=Int[]
    r=M
    while r>=max(2,b*b)
        push!(dips,r)
        r=min(r-2,r*b÷(b+1))
    end
    unit=charge ? big(M) : foldl(lcm,BigInt.(dips);init=big(1))
    n=2M+1
    p=fill(unit,n+tail)
    if charge
        for t=1:n
            p[t]+=t-1
        end
        A=big(1)
        U=big(M)
    else
        p[M+1:end].=3unit
        for r in dips
            p[n-r+1]-=unit÷r
        end
        A=U=prior=top=big(0)
        for j=M+2:n
            d=3unit-p[j]
            A=max(A,prior+(n+1-j+tail)*d)
            prior+=d
            top=max(top,d)
            U+=top
        end
        U+=tail*top
    end
    p[n+1:end].=p[n]
    if M<=27
        @assert brute138(p,Int(charge),M)==(A,U)
    end
    @assert A<=U
    if charge
        @assert U==M*A
    elseif tail>=M
        @assert U<=3A
    end
    (;M,charge,tail,dips=charge ? 0 : length(dips),unit,A,U,status="EXACT")
end
function run138()
    rows=[case138(M,c,t) for M in 3 .^ (1:8) for c in (false,true) for t in (0,M)]
    write3("E138.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run138()
