include("phase3.jl")
include("read3.jl")
function bound129(n,up)
    mode=up ? RoundUp : RoundDown
    other=up ? RoundDown : RoundUp
    p=setrounding(BigFloat,other) do
        BigFloat(pi,other)
    end
    step=BigFloat(1)/(2n)
    total=BigFloat(0)
    for i=n:2n-1
        h=step*(i+!up)
        w=step*(i+up)
        # These products are exact dyadic numbers.
        v=h*(2-h)
        x=(2w-1)*(2-w)
        y=w*(1-w)
        den=setrounding(BigFloat,other) do
            p*sqrt(v)
        end
        ang=if y==0
            BigFloat(1)/2
        else
            # r/(1+r^2) = sqrt(x*y)/(x+y).
            setrounding(BigFloat,mode) do
                (atan(sqrt(x/y))+sqrt(x*y)/(x+y))/p
            end
        end
        total=setrounding(BigFloat,mode) do
            total+ang/den
        end
    end
    a=total*step
    u=BigFloat(1)/2
    v=setrounding(BigFloat,mode) do
        (u+a)/(u-a)
    end
    Float64(a,mode),Float64(v,mode)
end
function run129()
    rows=setprecision(BigFloat,192) do
        map((16,256,4096,65536)) do n
            lo,rlo=bound129(n,false)
            hi,rhi=bound129(n,true)
            @assert 0<lo<hi<1/12 && 1<rlo<rhi
            (;n,lo,hi,rlo,rhi,status="BOUNDED")
        end
    end
    @assert all(rows[i].lo<rows[i+1].lo<rows[i+1].hi<rows[i].hi for i=1:3)
    write3("E129.csv",rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && run129()
