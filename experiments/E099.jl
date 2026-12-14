include("phase3.jl")
include("read3.jl")
transition99(s)=s==1 ? [8 2;6 4] : [7 3;9 1]
function mat99(s,l)
    a=big(25)^(2l)
    b=big(27)^(2l)
    M=Diagonal([a,b])*transition99(s)
    M,10big(25)^(l+1)*big(27)^(l-1)
end
function root99(s,l)
    M,d=mat99(s,l)
    t=tr(M)
    z=(M[1,1]-M[2,2])^2+4M[1,2]*M[2,1]
    scale=big(2)^128
    num=t*scale+isqrt(z*scale^2)
    a=div(num,2d)
    (a,a+1,scale)
end
function critical99(s,q)
    u=s==1 ? 6 : 23
    a,b,x=root99(s,u)
    c,d,_=root99(s,u+1)
    @assert b<x<c && root99(s,u-1)[2]<x
    h=x^q
    lo=0
    hi=q
    while lo+1<hi
        m=(lo+hi)÷2
        if a^(q-m)*c^m>h
            hi=m
        else
            @assert b^(q-m)*d^m<h
            lo=m
        end
    end
    u,lo,hi
end
function risk99(s,l,B)
    Q=Int128(1)<<88
    current=zeros(Int128,2,2B+1)
    next=similar(current)
    current[1,1]=3Q÷4
    current[2,1]=Q÷4
    lost=dead=Int128(0)
    P=transition99(s)
    for x in l
        fill!(next,0)
        for i=1:2,d=0:2B
            z=current[i,d+1]
            z==0 && continue
            a=i==1 ? max(0,d+1-2x)+1 : d+2x+2
            if d+1>2B || a>2B
                dead+=z
            else
                one=z*P[i,1]÷10
                two=z*P[i,2]÷10
                next[1,a+1]+=one
                next[2,a+1]+=two
                lost+=z-one-two
            end
        end
        current,next=next,current
    end
    @assert sum(current)+dead+lost==Q
    dead,dead+lost,Q
end
function brute99(s,l,B)
    P=transition99(s)
    prob=big(0)//1
    for z in Iterators.product(fill(1:2,length(l))...)
        p=(z[1]==1 ? 3 : 1)//4
        e=m=dd=0
        for (j,i) in enumerate(z)
            j==1 || (p*=P[z[j-1],i]//10)
            e-=1
            dd=max(dd,m-e)
            e+=(i==1 ? 2 : -2)*l[j]
            m=max(m,e)
            e-=1
            dd=max(dd,m-e)
        end
        dd>2B && (prob+=p)
    end
    a,b,q=risk99(s,l,B)
    @assert big(a)//q<=prob<=big(b)//q
end
function case99(s,q)
    u,lo,hi=critical99(s,q)
    rows=NamedTuple[]
    for j in (lo,hi),kind in (:grouped,:spread)
        ls=[u+(kind==:grouped ? (i>q-j) : fld(i*j,q)-fld((i-1)*j,q)) for i=1:q]
        @assert sum(ls)==u*q+j
        mats=(mat99(s,u),mat99(s,u+1))
        A=Matrix{BigInt}(I,2,2)
        den=big(1)
        for l in ls
            W,d=mats[l-u+1]
            A=A*W
            den*=d
        end
        det=den^2-den*tr(A)+A[1,1]*A[2,2]-A[1,2]*A[2,1]
        @assert det!=0
        signroot=(det>0 && tr(A)<2den) ? -1 : 1
        mix=j==lo ? -1 : 1
        @assert s==1 ? signroot<=mix : signroot>=mix
        n=sum(ls)+2(q-1)
        B=floor(Int,log(n)/log(27/25))
        @assert (big(27)//25)^B<=n<(big(27)//25)^(B+1)
        low,high,unit=risk99(s,ls,B)
        push!(rows,(;s,q,u,j,kind,mix,signroot,n,B,low,high,unit,status="BOUNDED"))
        println((s,q,j,kind,mix,signroot,Float64(low/unit)))
    end
    rows
end
function run99()
    for s in (-1,1),B in (10,30,60)
        brute99(s,[3,7,6,7,4,10,8,8,3,4,3,5],B)
    end
    write3("E099.csv",reduce(vcat,(case99(s,q) for s in (-1,1) for q in (32,128,512,2048))))
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run99()
