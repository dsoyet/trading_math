include("phase3.jl")
include("read3.jl")
function small94()
    limit=2budget94(11*8+6-2)
    safe=Int128(0)
    mass=Int128(0)
    for mask=0:2047
        count_ones(mask)==6 || continue
        for bad=0:2047
            weight=3^(11-count_ones(bad))
            mass+=weight
            e=m=loss=0
            for j=0:10
                e-=1
                loss=max(loss,m-e)
                for _=1:(isodd(mask>>j) ? 7 : 6)
                    e+=isodd(bad>>j) ? -2 : 2
                    m=max(m,e)
                    loss=max(loss,m-e)
                end
                e-=1
                loss=max(loss,m-e)
            end
            loss<=limit && (safe+=weight)
        end
    end
    big(safe)//mass
end
function budget94(n)
    B=floor(Int,log(n)/log(9/8))
    @assert (big(9)//8)^B<=n<(big(9)//8)^(B+1)
    B
end
function case94(u,w,a,r,k,mode)
    q=k*r
    l=k*a
    n=(u+2)*q+(w-u)*l-2
    B=budget94(n)
    D=2B
    unit=Int128(1)<<80
    random=mode==:uniform
    cols=random ? l+1 : 1
    current=zeros(Int128,D+1,cols)
    next=similar(current)
    current[1,1]=unit
    err=dead=Int128(0)
    for i=1:q
        fill!(next,0)
        total=random ? q-i+1 : 1
        for j=(random ? max(0,i-1-q+l) : 0):(random ? min(l,i-1) : 0)
            long=random ? l-j : mode==:period ? Int(mod1(i,r)>r-a) : Int(i>q-l)
            for d=0:D
                p=current[d+1,j+1]
                p==0 && continue
                remain=p
                for z=0:1
                    times=z==1 ? long : total-long
                    times==0 && continue
                    len=z==1 ? w : u
                    part=p*times
                    good=div(3part,4total)
                    bad=div(part,4total)
                    remain-=good+bad
                    h=j+1+random*z
                    if d+1>D
                        dead+=good
                    else
                        next[max(0,d+1-2len)+2,h]+=good
                    end
                    x=d+2len+2
                    if x>D
                        dead+=bad
                    else
                        next[x+1,h]+=bad
                    end
                end
                err+=remain
            end
        end
        current,next=next,current
    end
    lo=sum(current)
    @assert lo+dead+err==unit
    hi=lo+err
    if q==11 && random
        @assert lo//unit<=small94()<=hi//unit
    end
    (;u,w,a,r,q,n,B,mode,twiceProfit=n+2-4q,unit,lo,hi,status=10lo>=9unit ? "SAFE" : 10hi<9unit ? "UNSAFE" : "OPEN")
end
function run94()
    rows=NamedTuple[]
    for (u,w,a,r) in ((6,7,6,11),(5,18,1,48))
        t=big(9)//8
        G(x)=t*(t^x+3/t^x)/4
        @assert G(u)^(r-a)*G(w)^a<1<((r-a)*G(u)+a*G(w))/r
        for k in (1,2,4,8,16,32,64)
            k==64 && r==48 && continue
            for mode in (:period,:grouped,:uniform)
                z=case94(u,w,a,r,k,mode)
                push!(rows,z)
                println((z.q,z.mode,Float64(z.lo/z.unit)))
            end
        end
    end
    write3("E094.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run94()
