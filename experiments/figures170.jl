include("summary163.jl")
const kk170=(32,64,128,256,512,1024)
const grid170=(0,128,256,384,512,768,1024)
function panel170(d)
    z=Dict{Tuple{Int,Int,Int,Symbol,Symbol},Vector{eltype(d)}}()
    for x in d
        x.account==:U && x.cap==4 && x.dp==0 || continue
        push!(get!(z,(x.H,x.K,x.dt,x.mode,x.kind),eltype(d)[]),x)
    end
    z
end
function figure170(d)
    io=IOBuffer()
    put(s)=println(io,s)
    rect(x,y,w,h,c)=put("""<rect x="$x" y="$y" width="$w" height="$h" rx="5" fill="$c"/>""")
    label(x,y,s,n=17,c="#18334a",a="start")=put("""<text x="$x" y="$y" font-size="$n" text-anchor="$a" fill="$c">$s</text>""")
    line(p,c,w)=put("""<polyline points="$p" stroke="$c" stroke-width="$w" fill="none"/>""")
    put("""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1200" viewBox="0 0 1440 1200">""")
    rect(0,0,1440,1200,"#f6f8fb")
    put("""<g font-family="Arial, Microsoft YaHei, sans-serif">""")
    label(44,49,"建仓间隔与共同平移   /   C · 50% 首仓上限 · 无账户约束",30)
    label(44,84,"H = 1024   ·   横向为误差半径 K   ·   24 条路径等权   ·   色深分别表示收益高、风险高",20)
    for col in 0:1,row in 0:1
        left=44+695col
        top=130+320row
        title=col==0 ? "Δt/K" : "Δt/H"
        label(left,top,title*(row==0 ? "    重选保证净利合计" : "    重选最坏峰值回撤均值 (%)"),21)
        for (j,k) in enumerate(kk170)
            x=left+98j
            label(x+44,top+30,k,17,"#455a70","middle")
            for (i,v) in enumerate(col==0 ? (0,0.25,0.5,1,2,4) : (0,0.125,0.25,0.5,0.75,1))
                y=top+39+37(i-1)
                j==1 && label(left,y+23,v)
                g=Int(v*(col==0 ? k : 1024))
                if g>1024
                    rect(x,y,90,32,"#e4e9ef")
                    label(x+45,y+22,"—",16,"#667788","middle")
                    continue
                end
                a=d[(1024,k,g==0 ? 0 : max(128,g),:C,:joint)]
                val=row==0 ? sum(x->x.now,a) : round(Int,100sum(x->x.ddN/x.ddD,a)/24)
                idx=clamp(fld(val,row==0 ? 4500 : 32)+1,1,5)
                colors=row==0 ? ("#e5f3f3","#b1dfda","#69c4b7","#197e78","#075653") :
                    ("#ffefdc","#ffd0a0","#f9a469","#be5927","#873412")
                rect(x,y,90,32,colors[idx])
                label(x+45,y+23,val,17,idx>=4 ? "white" : "#142e40","middle")
            end
        end
    end
    label(44,737,"小于 128 的正间隔落在同一时钟格内。灰格为 Δt > H。参考权益 200，允许负权益，回撤可超过 100%。",18)
    label(44,793,"共同 K = 64    /    各模式机会成本与配对差异合计",23)
    colors=("#087d78","#c6531c","#5844a3")
    for (j,s) in enumerate(("C − D","C − E","Σ |D − E|"))
        label(850+165(j-1),793,s,20,colors[j])
    end
    for (i,h) in enumerate((512,1024))
        x=100+695(i-1)
        label(x,840,"H = $h",20)
        for y in 0:2000:8000
            v=1090-y÷40
            line("$x,$v $(x+545),$v","#c7d4df",1)
            label(x-12,v+5,y,15,"#455a70","end")
        end
        pts=[String[] for j in 1:3]
        for g in grid170
            g>h && continue
            u=x+round(Int,545g/h)
            label(u,1120,g,15,"#455a70","middle")
            c,a,b=[d[(h,64,g,m,:joint)] for m in (:C,:D,:E)]
            for (j,v) in enumerate((sum(t->t.now,c)-sum(t->t.now,a),sum(t->t.now,c)-sum(t->t.now,b),
                                   sum(abs(s.now-t.now) for (s,t) in zip(a,b))))
                push!(pts[j],"$u,$(1090-round(Int,v/40))")
            end
        end
        for j in 1:3
            line(join(pts[j]," "),colors[j],4)
        end
    end
    label(44,1171,"横轴为名义间隔 Δt（期）。线段仅连接已测档位，右端归零来自禁止了全部增持。",18)
    put("</g></svg>")
    String(take!(io))
end
function tables170(d)
    io=IOBuffer()
    println(io,"# E170 · 建仓间隔配对表\n\n无账户、首仓上限 50%、无价差门槛，每行 24 路。净利、最大本金损失和近优包络端点均为逐路求和。回撤为逐路最大峰值回撤的等权均值，单位 %。正机会为分子，分母为同间隔原位有正收益的路径数。冻结按原位规则选择，三列区间涵盖全部原位候选。\n")
    for h in (512,1024),kind in (:joint,:mix,:ind)
        println(io,"## H=$h · $kind\n\n|K|Δt|模式|重选|冻结|正机会|重选损失|冻结损失|重选回撤|冻结回撤|100%|99%|95%|\n|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for k in (0,kk170...),g in grid170,m in (:A,:B,:C,:D,:E,:Z)
            key=(h,k,g,m,kind)
            haskey(d,key) || continue
            a=d[key]
            @assert length(a)==24
            q(f)=sum(f,a)
            dd(f)=round(100q(f)/24,digits=2)
            seg(l,u)=string(q(l),"…",q(u))
            vals=(k,g,m,q(x->x.now),q(x->x.frozen),string(count(x->x.now>0,a),"/",count(x->x.base>0,a)),
                q(x->x.loss),q(x->x.floss),dd(x->x.ddN/x.ddD),dd(x->x.fddN/x.fddD),
                seg(x->x.l100,x->x.u100),seg(x->x.l99,x->x.u99),seg(x->x.l95,x->x.u95))
            println(io,"|",join(vals,"|"),"|")
        end
        println(io)
    end
    rstrip(String(take!(io)))*"\n"
end
if abspath(PROGRAM_FILE)==@__FILE__
    data=panel170(read163("E170"))
    write(joinpath(@__DIR__,"../results/spacing170.svg"),figure170(data))
    write(joinpath(@__DIR__,"../PHASE4_SPACING_TABLES.md"),tables170(data))
end
