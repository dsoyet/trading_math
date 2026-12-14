include("E108.jl")
function frequencies108(t,i,j,x,y)
    I=data108(i...,x,y)
    J=data108(j...,x,y)
    a,b=I.f
    c,d=J.f
    @assert b<0<c
    scale=big(10)^9
    lo=floor(Int,scale*c/(c-a)/i[2])
    hi=ceil(Int,scale*d/(d-b)/i[2])
    lo2=floor(Int,scale*(-b)/(d-b)/j[2])
    hi2=ceil(Int,scale*(-a)/(c-a)/j[2])
    (;t,l1=i[1],s1=i[2],l2=j[1],s2=j[2],lo,hi,lo2,hi2,lower=lo+lo2,upper=hi+hi2,status="BOUNDED")
end
function run108b()
    setprecision(BigFloat,256) do
        rows=NamedTuple[]
        for (t,z) in enumerate((44,47,92))
            a,b=root108(t,z//big(100),(z+1)//big(100))
            L=frequencies108(t,basis108[t]...,a,b)
            R=frequencies108(t,basis108[t+1]...,a,b)
            @assert L.lower>R.upper
            if t==1
                @assert L.hi<R.lo
            end
            push!(rows,L,R)
            println((L,R))
        end
        write3("E108b.csv",rows)
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && now()<limit3 && run108b()
