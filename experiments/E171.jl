isdefined(@__MODULE__,:meta170) || include("E170.jl")
# k=64. The earliest decision for an add is the left edge of its original band.
function precision171(kind,l,n,t0,d,t)
    i=kind==:count ? n : fld(128*(t-t0)-64-d,64)
    @assert 0<=i<=20
    (64*l^i)÷4^i
end
function adapt171(b,bands,ids,kind,l)
    menu=fill(zero163,65,length(b.arcs))
    for j in axes(menu,2)
        menu[1,j]=bands[65,j]
        for k in 1:64
            menu[k+1,j]=worst163(menu[k,j],worst163(bands[65-k,j],bands[65+k,j]))
        end
    end
    mat=fill(zero163,129,length(b.plans))
    for j in ids
        j==1 && continue
        q=b.plans[j]
        t0=b.arcs[q[1]][1]
        for d in -64:64
            v=bands[d+65,q[1]]
            n=0
            for w in 2:4
                u=q[w]
                u==1 && break
                t,_,x,y=b.arcs[u]
                k=64
                if abs(y)>abs(x)
                    n+=1
                    k=precision171(kind,l,n,t0,d,t)
                end
                v=cat163(v,menu[k+1,u])
            end
            mat[d+65,j]=v
        end
    end
    mat
end
function feedback171(b,mat,g,a)
    val=zeros(Int,129,187)
    for j in g
        j==1 && continue
        t,_,_,y=b.arcs[b.plans[j][1]]
        col=17t+9+y
        for d in 1:129
            x=mat[d,j]
            good163(x,a) && (val[d,col]=max(val[d,col],x.g))
        end
    end
    maximum(minimum(val,dims=1))
end
function study171(i)
    r=path163(i)
    b=book163(r)
    m=meta170(b,r)
    bands=bands163(r,b)
    io=IOBuffer()
    ids=findall(x->x[1] in (512,1024),m)
    for kind in (:count,:elapsed),l in 4:-1:1
        mat=adapt171(b,bands,ids,kind,l)
        s=vec(reduce(worst163,mat,dims=1,init=inf163))
        if l==4
            @assert s[ids]==local163(b,menus163(bands,64),:ind)[ids]
        end
        for h in (512,1024),mode in (:A,:B,:C,:D,:E),dt in (0,256,384,512)
            mode in (:A,:B) && dt>0 && continue
            g=group170(b,m,h,mode,4,dt,0)
            for a in ac170[1:3]
                j=best170(g,s,a)
                y=feedback171(b,mat,g,a)
                @assert y>=s[j].g
                println(io,join((i,h,kind,l,a[1],mode,dt,s[j].g,y,j,-s[j].a),","))
            end
        end
    end
    String(take!(io))
end
if abspath(PROGRAM_FILE)==@__FILE__
    batch170(study171,"E171","path,H,kind,lambda4,account,mode,dt,now,adaptive,j,loss")
end
