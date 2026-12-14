include("phase3.jl")
include("read3.jl")
function walk85(y,n,k,b,rootn=isqrt(n))
    den=270rootn
    num=88rootn+15k
    cash=b*den
    u=v=w=z=p=0
    lo=hi=n
    lower=upper=-1
    for j=1:n
        loss=p*num-w*den
        if lower<0 && loss>cash-4den
            lo,lower=j-1,w
        end
        if loss>cash
            hi,upper=j-1,w
            break
        end
        gain=y[j]-2
        allowed=p*num<=cash+u*den
        u,v=v,allowed ? max(v,u+gain) : v
        z,w=w,max(w,z+gain)
        p+=y[j]
    end
    if hi<n
        for j=hi+1:n
            z,w=w,max(w,z+y[j]-2)
        end
    end
    lower<0 && (lower=w)
    upper<0 && (upper=w)
    @assert lower<=v<=upper<=w && lo<=hi
    (;full=w,value=v,lo,hi,lower,upper)
end
function check85()
    function brute(y,k,b)
        λ=44//135+k//288
        P=30
        C=1+λ*P+b
        best=0//1
        function visit(i,price,e,peak)
            best=max(best,e-C)
            i>8 && return
            visit(i+1,price+y[i],e,peak)
            for s in (-1,1)
                x=e-1
                z=x+s*y[i]
                m=max(peak,z)
                min(x-λ*price,z-λ*(price+y[i]))>=0 || continue
                max(peak-x,m-z+1)<=2 || continue
                visit(i+2,price+sum(y[i:min(8,i+1)]),z-1,m)
            end
        end
        visit(1,P,C,C)
        best
    end
    for a=0:255,k=-1:1,b in (0,1,2,4)
        y=[isodd(a>>i) ? 6 : 3 for i=0:7]
        @assert walk85(y,8,k,b,16).value==brute(y,k,b)
    end
    h=[-25,-7,13,19].//30
    states=[0,1,3,4]
    π=[6,4,2,3].//15
    q=zeros(Rational{Int},4,4)
    var=0//1
    for i=1:4
        drift=0//1
        for y in (3,6)
            x=max(0,y-2-states[i])
            j=findfirst(==(x),states)
            q[i,j]+=1//2
            z=44y//135-x+h[j]-h[i]
            drift+=z
            var+=π[i]*z^2/2
        end
        @assert drift==0
    end
    @assert q'*π==π && dot(π,states)==22//15 && var==778//3375
end
function sample85(i)
    y=ifelse.(rand(Xoshiro(5510000+i),Bool,65536),6,3)
    [(;i,n,k,a,walk85(y,n,k,a*isqrt(n)÷4)...) for n in (256,4096,65536) for k=-1:1 for a in (1,2,4)]
end
function run85()
    check85()
    for block=1:16
        file="E085-$block.csv"
        isfile(joinpath(phase3,file)) && continue
        now()<limit3 || return
        rows=Vector{typeof(sample85(1))}(undef,512)
        Threads.@threads for j=1:512
            rows[j]=sample85((block-1)*512+j)
        end
        write3(file,reduce(vcat,rows))
        println(block)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run85()
