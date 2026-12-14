include("phase3.jl")
include("read3.jl")
function solve61(x,c,h)
    u=v=-c
    a=b=0
    for r in x
        A,B=u>=v-2c,v>=u-2c
        u,v=max(u,v-2c)+(r+h),max(v,u-2c)-(r+h)
        a,b=(A ? a : b)+1,(B ? b : a)-1
    end
    V=max(u,v)-c
    M=u>v ? a : b
    n=length(x)
    l=zeros(n)
    for t=2:n
        l[t]=clamp(l[t-1]+(x[t-1]+h),-c,c)
    end
    R=f=0.
    p=m=0
    for t=n:-1:1
        q=sign(l[t]+(x[t]+h)+R)
        f+=q*(x[t]+h)-c*abs(q-p)
        m+=Int(q)
        p=q
        R=clamp(R+(x[t]+h),-c,c)
    end
    @assert m==M && abs(f-c-V)<1e-6 && abs(p)==1
    V/n,M/n
end
function run61()
    rows=NamedTuple[]
    for i=1:64
        z=randn(Xoshiro(3910000+i),262144)
        for rho in (-.6,0.,.6)
            x=copy(z)
            for j=2:length(x)
                x[j]=rho*x[j-1]+sqrt(1-rho^2)*z[j]
            end
            for c in (0.,.5,2.)
                now()<limit3 || return
                v,m=solve61(x,c,0.)
                for h in (1/16,1/64,1/256)
                    a,p=solve61(x,c,h)
                    b,q=solve61(x,c,-h)
                    @assert p>=m>=q
                    push!(rows,(;i,rho,c,h,v,m,a,p,b,q))
                end
            end
        end
    end
    write3("E061.csv",rows)
end
run61()
