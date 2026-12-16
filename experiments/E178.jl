isdefined(@__MODULE__,:plans174) || include("dynamic174.jl")
const classes178=(:all,:no128,:no256,:noFull,:noFlat,:mono,:noCut,:constant)
# Five decision blocks of lengths 512,128,128,256,256. Each block is monotone.
function flags178(q)
    a,b,c,d,e=q
    cut=b<a
    (true,!(cut && c>b),!(cut && max(c,d)>b) && !(c<b && d>c),
        !(cut && c>=a),!(cut && b==0 && c>0),issorted(q),!cut,all(==(a),q))
end
function pay178(q,p,u,a)
    result174(q,([p],[u],[28-u],[8],[8]),a).g
end
function summarize178(l,r,mask,ix)
    # Prefix index determines q before the shock and during the shock.
    left=fill(-bad174,25)
    right=copy(left)
    fixed=-bad174
    for j in eachindex(l)
        mask[j][ix] || continue
        h=cld(j,125)
        left[h]=max(left[h],l[j])
        right[h]=max(right[h],r[j])
        fixed=max(fixed,min(l[j],r[j]))
    end
    left,right,fixed
end
function counts178(l,r,mask,ix,target)
    n=m=0
    fixed=0
    for h in 1:25
        a=b=c=d=0
        for j in 125h-124:125h
            x=l[j]>=target
            y=r[j]>=target
            avoid=mask[j][ix]
            a+=x
            b+=y
            c+=x && avoid
            d+=y && avoid
            fixed+=x && y && avoid
        end
        n+=c*d
        m+=(a-c)*(b-d)
    end
    # Policies avoiding on both branches, policies using on both, common plans avoiding.
    n,m,fixed
end
const head178="p,depth,up,account,e,m,ban,best,restricted,skipDown,skipUp,fixed,fixedBan,oracle,level,target,total,avoidBoth,useBoth,fixedCount,fixedAvoid"
function batch178()
    io=IOBuffer()
    println(io,head178)
    mask=map(flags178,plans174)
    for (p,depth,up) in ((40,8,4),(40,12,4),(40,24,4),(40,32,4),(40,32,12),(40,48,4),
                         (8,24,4),(8,56,4),(80,32,4),(120,32,4),(40,32,0)),a in accounts174
        l=[pay178(q,p,-depth,a) for q in plans174]
        r=[pay178(q,p,up,a) for q in plans174]
        v,w,f=summarize178(l,r,mask,1)
        best=maximum(min.(v,w))
        oracle=min(maximum(l),maximum(r))
        for (ix,ban) in enumerate(classes178)
            x,y,fb=summarize178(l,r,mask,ix)
            restricted=maximum(min.(x,y))
            down=maximum(min.(x,w))
            upval=maximum(min.(v,y))
            @assert 0<=fb<=restricted<=min(down,upval)<=max(down,upval)<=best<=oracle
            for level in (100,99,95)
                target=cld(level*best,100)
                total=counts178(l,r,mask,1,target)[1]
                skip,use,_=counts178(l,r,mask,ix,target)
                ft=cld(level*f,100)
                fc=counts178(l,r,mask,1,ft)[3]
                fa=counts178(l,r,mask,ix,ft)[3]
                @assert (restricted>=target)==(skip>0)
                @assert (max(down,upval)<target)==(use==total)
                @assert (fb>=ft)==(fa>0)
                println(io,join((p,depth,up,a...,ban,best,restricted,down,upval,f,fb,oracle,level,
                    target,total,skip,use,fc,fa),","))
            end
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    write(joinpath(@__DIR__,"../results/E178.csv"),batch178())
end
