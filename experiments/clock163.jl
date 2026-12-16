using Random
const ks163=(0,1,2,4,8,16,32,64,128,256)
const kinds163=(:joint,:ind,:mix,:entry,:add,:cut,:exit)
const modes163=(:A,:B,:C,:D,:E,:F,:L,:G,:Z)
const accounts163=((:U,100000,100000),(:P,200,200),(:P,400,400),(:P,1200,1200),(:P,960,1200),
                    (:R,200,200),(:R,400,400),(:R,1200,1200),(:R,960,1200),(:P,1000,1200),(:R,1000,1200))
const pad163=256
function path163(i)
    rng=Xoshiro(4166+div(i-1,3))
    u=rand(rng,-3:3,1793)
    # Use the same innovation indices for each family.
    mod1(i,3)==1 && return u[2:end]
    mod1(i,3)==2 && return [u[j+1]+(isodd(cld(j,320)) ? 1 : -1) for j in 1:1792]
    diff(u)
end
struct Cash163
    g::Int
    a::Int
    b::Int
    f::Int
end
const zero163=Cash163(0,0,0,0)
@inline one163(y)=Cash163(y,min(0,y),min(0,5y),min(y,5y))
@inline function cat163(x,y)
    Cash163(x.g+y.g,min(x.a,x.g+y.a),min(x.b,x.f+5*y.a,x.g+y.b),min(x.f+5*y.g,x.g+y.f))
end
@inline worst163(x,y)=Cash163(min(x.g,y.g),min(x.a,y.a),min(x.b,y.b),min(x.f,y.f))
@inline function good163(p,account)
    z,e,m=account
    z==:U || (z==:R ? e+p.a>=160 : (e+p.a>=4*m÷5 && e+p.b>=0))
end
@inline function need163(p,z)
    z==:U ? 0 : z==:R ? max(0,-40-p.a) : max(0,-200-p.b)
end
# Arc: clock index, next event index, old quantity, target quantity
const Arc163=NTuple{4,Int}
struct Book163
    arcs::Vector{Arc163}
    plans::Vector{NTuple{4,Int}}
    tags::Vector{Int}
    n::Int
end
function book163(r,n=10,step=2)
    @assert n in 1:10 && step in (1,2,4) && length(r)>=128n+512
    prices=[0;cumsum(r)]
    arcs=Arc163[(0,0,0,0)]
    ids=Dict{Arc163,Int}()
    plans=NTuple{4,Int}[(1,1,1,1)]
    tags=[0]
    pending=Tuple{Int,Int,Int}[]
    function save()
        lots=Int[]
        mask=opening=0
        idx=ones(Int,4)
        for (j,(t,x,y)) in enumerate(pending)
            u=j==length(pending) ? t+1 : pending[j+1][1]
            arc=(t,u,x,y)
            idx[j]=get!(ids,arc) do
                push!(arcs,arc)
                length(arcs)
            end
            p=prices[257+128t]
            if x==0
                opening=max(opening,abs(y))
            elseif abs(y)>abs(x)
                profit=sign(x)*(abs(x)*p-sum(lots))
                mask|=profit<0 ? 1 : profit>0 ? 2 : 4
            end
            while length(lots)>abs(y)
                popfirst!(lots)
            end
            while length(lots)<abs(y)
                push!(lots,p)
            end
        end
        push!(plans,Tuple(idx))
        push!(tags,8opening+mask)
    end
    function visit(lo,x)
        for t in lo:n,y in -8:step:8
            (x==y || x*y<0 || (y!=0 && (t==n || length(pending)==3))) && continue
            push!(pending,(t,x,y))
            if y==0
                save()
            end
            length(pending)<4 && t<n && visit(t+1,y)
            pop!(pending)
        end
    end
    visit(0,0)
    Book163(arcs,plans,tags,n)
end
function allowed163(mode,cap,tag)
    opening,mask=divrem(tag,8)
    mode in (:C,:D,:E,:F,:Z) && opening>cap && return false
    ban=mode in (:B,:F) ? 7 : mode in (:D,:L) ? 1 : mode in (:E,:G) ? 2 : mode==:Z ? 3 : 0
    mask&ban==0
end
function kind163(a)
    _,_,x,y=a
    x==0 ? :entry : y==0 ? :exit : abs(y)>abs(x) ? :add : :cut
end
function hold163(r,x,l,h)
    (x==0 || h<=l) && return zero163
    g=m=a=b=0
    @inbounds for t in l+1:h
        g+=x*r[t]
        m=max(m,g)
        a=min(a,g)
        b=min(b,5g-4m)
    end
    Cash163(g,a,b,5g-4m)
end
# Exact cash profiles for each offset within a non-overlapping event band.
function bands163(r,book)
    tab=fill(zero163,129,length(book.arcs))
    prefix=Vector{Cash163}(undef,129)
    suffix=similar(prefix)
    for j in 2:length(book.arcs)
        t,u,x,y=book.arcs[j]
        l=256+128t-64
        prefix[1]=zero163
        suffix[129]=hold163(r,y,l+128,256+128u-64)
        for d in 1:128
            prefix[d+1]=cat163(prefix[d],one163(x*r[l+d]))
            suffix[129-d]=cat163(one163(y*r[l+129-d]),suffix[130-d])
        end
        for d in 1:129
            tab[d,j]=cat163(cat163(prefix[d],one163(-abs(y-x))),suffix[d])
        end
    end
    tab
end
function menus163(bands,k)
    n=size(bands,2)
    out=Matrix{Cash163}(undef,n,4)
    for j in 1:n
        neg=pos=bands[65,j]
        for d in 1:k
            neg=worst163(neg,bands[65-d,j])
            pos=worst163(pos,bands[65+d,j])
        end
        out[j,1]=bands[65,j]
        out[j,2]=neg
        out[j,3]=pos
        out[j,4]=worst163(neg,pos)
    end
    out
end
@inline function chain163(v,q)
    @inbounds cat163(cat163(v[q[1]],v[q[2]]),cat163(v[q[3]],v[q[4]]))
end
function local163(book,menu,kind)
    if kind==:mix
        lo=view(menu,:,2)
        hi=view(menu,:,3)
        return [worst163(chain163(lo,q),chain163(hi,q)) for q in book.plans]
    end
    v=[menu[j,kind==:ind || kind163(a)==kind ? 4 : 1] for (j,a) in enumerate(book.arcs)]
    [chain163(v,q) for q in book.plans]
end
function joint163!(total,r,book,lo,hi,origin=256)
    tmp=fill(zero163,length(book.arcs))
    # precompute unchanged holdings for each signed size and span
    spans=fill(zero163,17,11,11)
    for d in -hi:hi
        abs(d)<lo && continue
        for y in -8:8,t in 0:book.n-1
            l=origin+128t+d
            spans[y+9,t+1,t+2]=hold163(r,y,l,l+128)
            for j in 0:t-1
                spans[y+9,j+1,t+2]=cat163(spans[y+9,j+1,t+1],spans[y+9,t+1,t+2])
            end
        end
        for j in 2:length(tmp)
            t,u,x,y=book.arcs[j]
            tmp[j]=cat163(one163(-abs(y-x)),y==0 ? zero163 : spans[y+9,t+1,u+1])
        end
        @inbounds for j in eachindex(total)
            total[j]=worst163(total[j],chain163(tmp,book.plans[j]))
        end
    end
    total
end
const inf163=Cash163(ntuple(_->10^8,4)...)
function each163(f,r,book,maxk=256)
    total=fill(inf163,length(book.plans))
    bands=bands163(r,book)
    lo=0
    for k in ks163
        k>maxk && break
        joint163!(total,r,book,lo,k)
        f(:joint,k,total)
        lo=k+1
        k>64 && continue
        menu=menus163(bands,k)
        for kind in kinds163[2:end]
            f(kind,k,local163(book,menu,kind))
        end
    end
end
function long166(i)
    rng=Xoshiro(4166+div(i-1,3))
    center=rand(rng,-3:3,1793)
    b=2048-256
    u=vcat(rand(rng,-3:3,b),center,rand(rng,-3:3,b))
    r=mod1(i,3)==3 ? diff(u) : mod1(i,3)==1 ? u[2:end] :
        [u[j+1]+(isodd(cld(j-b,320)) ? 1 : -1) for j in 1:length(u)-1]
    @assert r[b+1:end-b]==path163(i)
    r
end
