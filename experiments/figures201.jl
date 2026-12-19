isdefined(@__MODULE__,:curves206) || include("E205.jl")
function plot201(data,groups,names,title;raw=0,all=false)
    tbl=curves206(data)
    io=IOBuffer()
    put(s)=println(io,s)
    label(x,y,t,n=18,c="#1b344a",a="start")=put("""<text x="$x" y="$y" font-size="$n" fill="$c" text-anchor="$a">$t</text>""")
    box(x,y,w,h,c)=put("""<rect x="$x" y="$y" width="$w" height="$h" rx="10" fill="$c"/>""")
    line(z,c,w=2,d="none")=put("""<polyline points="$z" fill="none" stroke="$c" stroke-width="$w" stroke-dasharray="$d" stroke-linejoin="round"/>""")
    put("""<svg xmlns="http://www.w3.org/2000/svg" width="1440" height="1200" viewBox="0 0 1440 1200">""")
    box(0,0,1440,1200,"#eff4f7")
    put("""<g font-family="Microsoft YaHei, Arial, sans-serif">""")
    label(44,52,title,32)
    label(44,89,"固定持有 16 格   /   横轴为最大误差 K   /   实线含提前与延迟，虚线仅含零及延迟",19)
    for (side,color,x) in (("左侧","#1263a1",1010),("右侧","#c44818",1210))
        line("$x,49 $(x+55),49",color,4)
        line("$x,71 $(x+55),71",color,4,"7 5")
        label(x+68,67,side,22,color)
    end
    for (i,(g,name)) in enumerate(zip(groups,names)),col in 1:2
        j=(all ? 7 : 4)+2(col-1)
        x=36+694(col-1)
        y=115+342(i-1)
        box(x,y,674,326,"#ffffff")
        label(x+24,y+36,name*"    /    "*(col==1 ? "胜率（%）" : "平均净收益"),21)
        vals=[tbl[(g,raw,s,"equal",m,k)][j]*(col==1 ? 100 : 1) for s in ("L","R"),m in ("joint","late"),k in 0:16]
        step=col==1 ? 5.0 : maximum(vals)-minimum(vals)>2 ? 1.0 : 0.5
        lo=floor(minimum(vals)/step)*step
        hi=ceil(maximum(vals)/step)*step
        col==2 && (lo=min(lo,0);hi=max(hi,0))
        X(k)=x+78+35k
        Y(v)=round(y+277-210*(v-lo)/(hi-lo),digits=2)
        for t in range(lo,hi,length=5)
            z=Y(t)
            line("$(X(0)),$z $(X(16)),$z","#d6e2e8",1)
            label(x+65,z+5,col==1 ? @sprintf("%.1f",t) : @sprintf("%.2f",t),15,"#486377","end")
        end
        for k in 0:4:16
            label(X(k),y+305,string(k),16,"#486377","middle")
        end
        for s in 1:2,m in 1:2
            pts=join(["$(X(k)),$(Y(vals[s,m,k+1]))" for k in 0:16]," ")
            line(pts,s==1 ? "#1263a1" : "#c44818",3.5,m==1 ? "none" : "8 5")
        end
    end
    label(45,1174,"冻结成交区间，逐偏移等权。提前是反事实压力测试。每幅图独立刻度，收益含双边费用。",18)
    put("</g></svg>")
    String(take!(io))
end
function figures201(s)
    g=["F1","F3","F4"]
    labels=["独立高斯","正自相关","负自相关"]
    (plot201(s,g,labels,"已入场交易  ·  对称平移与仅延迟"),
     plot201(s,g,labels,"全部机会  ·  未确认计零与空仓",all=true))
end
if abspath(PROGRAM_FILE)==@__FILE__
    a,b=figures201(read(joinpath(out,"E201.csv"),String))
    write(joinpath(out,"shift201.svg"),a)
    write(joinpath(out,"shift201all.svg"),b)
end
