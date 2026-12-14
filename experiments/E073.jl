include("phase3.jl")
include("read3.jl")
function dual73(y,d)
    # weighted median of the absolute-value breakpoints, clipped to the segment
    p=-y./d
    k=sortperm(p)
    half=sum(abs,d)/2
    j=k[findfirst(>=(half),cumsum(abs.(d[k])))]
    h=clamp(p[j],-1.,1.)
    g=y+h*d
    q=sign.(g)
    if abs(h)<1
        q[j]=0
        q[j]=clamp(-dot(q,d)/d[j],-1.,1.)
    end
    low=dot(q,y)-abs(dot(q,d))
    high=sum(abs,g)
    @assert abs(high-low)<1e-8
    (;loss=sum(abs,y)-high,h,gap=abs(high-low))
end
function full73(x,r,p)
    # r is 5 times the correlation; probabilities below use units of 1/100
    allval=plus=minus=actual=0
    for id=0:80
        q=digits(id;base=3,pad=4).-1
        raw=[(v=sum(q[t]*x[t+(t<=2 ? i : j)] for t=1:4),w=5*(5+(i==j ? r : -r))) for i in (0,2) for j in (0,2)]
        a=min(raw[1].v,raw[4].v)
        b=min(raw[2].v,raw[3].v)
        allval=max(allval,min(a,b))
        plus=max(plus,a)
        minus=max(minus,b)
        for z in raw
            if sum(t->t.v<z.v ? t.w : 0,raw)<=p
                actual=max(actual,z.v)
            end
        end
    end
    @assert actual==max(allval,5*(5-r)<=p ? plus : 0,5*(5+r)<=p ? minus : 0)
    (;r,p,allval,plus,minus,actual)
end
function run73()
    rows=NamedTuple[]
    for i=1:512
        now()<limit3 || return
        x=randn(Xoshiro(4710000+i),8194)
        for b in (16,256,4096)
            y=(x[1:2b]+x[3:2b+2])/2
            d=(x[1:2b]-x[3:2b+2])/2
            a=dual73(y[1:b],d[1:b])
            w=dual73(y[b+1:end],d[b+1:end])
            f=dual73(y,d)
            d[b+1:end].*=-1
            g=dual73(y,d)
            @assert max(f.loss,g.loss)<=a.loss+w.loss+1e-8
            push!(rows,(;i,b,full=a.loss+w.loss,common=f.loss,opposite=g.loss,gap=max(a.gap,w.gap,f.gap,g.gap),weights=join((a.h,w.h,f.h,g.h),':')))
        end
    end
    write3("E073.csv",rows)
    discrete=NamedTuple[]
    for i=1:32,r in (-5,-4,0,4,5),p in (4,5,24,25,45)
        x=rand(Xoshiro(4720000+i),[-2,-1,1,2],6)
        push!(discrete,(;i,full73(x,r,p)...))
    end
    write3("E073-grid.csv",discrete)
    for (key,g) in groups3(t->(t.i>256,t.b),rows)
        println(key," ",(mean(t.full for t in g),mean(abs(t.full-t.common-t.opposite) for t in g),cor([t.common for t in g],[t.opposite for t in g]),count(t->t.common<t.opposite,g)))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && run73()
