from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Rectangle
import numpy as np
import Main as sq

AQUI = Path(__file__).resolve().parent
SAIDA = AQUI.parent / 'figuras'
SAIDA.mkdir(exist_ok=True)
tinta, cinza = '#142F44', '#455C6C'
azul, verde, ouro, violeta = '#246299', '#006F72', '#B95B1A', '#794B89'
grelha, linha = '#D6E0E2', '#8DA4AE'
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Liberation Sans', 'Arial', 'DejaVu Sans'],
    'pdf.fonttype': 42, 'mathtext.fontset': 'dejavusans', 'font.size': 9,
    'text.color': tinta, 'axes.labelcolor': tinta, 'axes.labelsize': 9.2,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .65,
    'axes.edgecolor': linha, 'xtick.color': cinza, 'ytick.color': cinza,
    'xtick.labelsize': 8.6, 'ytick.labelsize': 8.6, 'xtick.major.size': 2.7,
    'ytick.major.size': 0, 'xtick.major.width': .6, 'xtick.major.pad': 3,
    'ytick.major.pad': 4, 'lines.solid_capstyle': 'round',
    'axes.unicode_minus': False, 'path.simplify': False,
    'pdf.compression': 9, 'figure.facecolor': 'white',
})
LARGURA = 16.5/2.54


def numero(x, n=1):
    return f'{x:.{n}f}'.replace('.', ',')


def eixos(ax, dx=None, dy=None):
    ax.set_axisbelow(True)
    ax.grid(axis='y', color=grelha, lw=.5)
    if dx is not None:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: numero(x, dx)))
    if dy is not None:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: numero(y, dy)))


def guardar(fig, nome):
    fig.savefig(SAIDA / (nome+'.pdf'), metadata={
        'Title': nome.replace('_', ' ').capitalize(),
        'Author': 'Tiago Bernardo e Gabriel Marques'})
    fig.savefig(SAIDA / (nome+'.png'), dpi=300)
    plt.close(fig)


def perdas(r):
    s = r['espectro']
    l, I, E, pin = (s[k] for k in ('lambda_nm', 'irradiancia', 'energia_fotao_eV', 'P_in'))
    limite = sq.h * sq.c * 1e9 / (1.10 * sq.q)
    m = l <= limite
    pares = 1.10*I[m]/E[m]
    pabs = sq.trapezoid(I[m], l[m])
    ppar = sq.trapezoid(pares, l[m])
    frac = np.array([ppar, pabs-ppar, pin-pabs])/pin*100
    print('Energia dos pares, termalização e transmissão (%):', frac)
    fig = plt.figure(figsize=(LARGURA, 2.55))
    ax = fig.add_axes([.095, .218, .89, .746])
    eixos(ax, dy=1)
    ax.set_xlim(280, 2000)
    ax.set_xticks([300,500,700,900,1100,1300,1500,1700,1900])
    ax.set_ylim(0, 1.78)
    ax.set_yticks([0., .4, .8, 1.2, 1.6])
    ax.set_ylabel('Irradiância espetral (W/(m²·nm))', labelpad=5)
    ax.set_xlabel('Comprimento de onda (nm)', labelpad=4)

    ax.fill_between(l[m], pares, I[m], facecolor='#F5B977', lw=0)
    ax.fill_between(l[m], 0, pares, facecolor='#76C3BF', lw=0)
    ax.fill_between(l[~m], 0, I[~m], facecolor='#B7C7D2', lw=0)
    ax.add_patch(Rectangle((1200, .56), 800, .96, facecolor='white', linewidth=0, zorder=1.6))
    ax.plot(l, I, color=tinta, lw=.45)
    ax.plot(l[m], pares, color=verde, lw=.55)
    ax.axvline(limite, color=cinza, ls=(0, (3, 2)), lw=.8)
    ax.text(limite+24, 1.73, 'Limiar do silício  ·  1127 nm',
            va='top', fontsize=8.85, color=cinza, weight='bold')
    for i, (rotulo, cor, fundo) in enumerate([
            ('Termalização', ouro, '#F5B977'), ('Energia dos pares', verde, '#76C3BF'),
            ('Transmissão', cinza, '#B7C7D2')]):
        y=1.30-i*.304
        ax.add_patch(Rectangle((1250, y-.066), 44, .132, color=fundo, zorder=2, linewidth=0))
        ax.text(1320, y, rotulo, va='center', color=tinta, fontsize=9.35)
        ax.text(1965, y, numero(frac[[1,0,2][i]])+' %', va='center', ha='right',
                color=cor, fontsize=9.6, weight='bold')
    guardar(fig, 'balanco_espectral')


def painel(fig, x, rotulo):
    fig.text(x, .954, rotulo, fontsize=9.55, weight='bold', ha='left', va='top')


def dois_fotoes():
    fig=plt.figure(figsize=(LARGURA,2.52))
    painel(fig,.016,'(a)   Silício')
    painel(fig,.531,'(b)   Arsenieto de gálio')
    for i,eg in enumerate([1.10,1.42]):
        ax=fig.add_axes([.082+.5*i,.067,.407,.748])
        ax.set_xlim(0,1)
        ax.set_ylim(-.48,2.57)
        ax.set_xticks([])
        ax.set_yticks([0.,1.0,2.0])
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: numero(x,1)))
        ax.spines['bottom'].set_visible(False)
        ax.axhspan(-.48,0,facecolor='#DBE9F6',lw=0)
        ax.axhspan(eg,2.57,facecolor='#E1F2EF',lw=0)
        ax.axhline(0,lw=.9,c=azul)
        ax.axhline(eg,lw=.9,c=verde)
        ax.set_ylabel('Energia (eV)', labelpad=5)
        ax.text(.5,2.343,'Banda de condução',va='center',ha='center',fontsize=9.0,
                color=verde,weight='bold')
        ax.text(.5,-.232,'Banda de valência',va='center',ha='center',fontsize=9.0,
                color=azul,weight='bold')
        def seta(x,y0,y1,cor,estilo='-|>',ls='-',lw=1.42):
            ax.annotate('',xy=(x,y1),xytext=(x,y0),arrowprops={
                'arrowstyle':estilo,'color':cor,'linestyle':ls,'lw':lw,
                'mutation_scale':10.5,'shrinkB':.1,'shrinkA':.1})
        seta(.076,0,eg,tinta,'<->',lw=.97)
        ax.text(.108,eg*.50,numero(eg,2)+' eV',fontsize=9.1,color=tinta,
                ha='left',va='center',weight='bold')
        seta(.42,0,1.30,azul if i==0 else cinza,ls='-' if i==0 else (0,(2,2)),
             estilo='-|>' if i==0 else '-')
        if i:
            ax.scatter(.42,1.30,s=25,marker='x',lw=1.32,color=cinza,zorder=6)
        ax.text(.402,1.72,'1,30 eV',fontsize=9.0,color=azul if not i else cinza,
                va='center',ha='center',weight='bold')
        if not i:
            ax.plot([.42,.42],[1.37,1.56],color=azul,lw=.55)
        else:
            ax.plot([.42,.42],[1.41,1.56],color=cinza,lw=.55)
        seta(.67,0,2,azul)
        ax.text(.838,1.988,'2,00 eV',fontsize=9,color=azul,ha='center',
                va='center',weight='bold')
        ax.plot([.67,.67],[1.96,2.01],lw=.3,color=azul)
        ax.plot([.67,.72],[2,2],lw=.74,color=ouro)
        seta(.72,2,eg,ouro,lw=1.24)
        ax.text(.86,(2+eg)/2,numero(2-eg,2)+' eV',fontsize=8.6,color=ouro,ha='center',
                va='center',weight='bold')
    guardar(fig,'dois_fotoes')


def potencia(r):
    fig = plt.figure(figsize=(LARGURA, 2.45))
    painel(fig, .018, '(a)   Corrente fornecida pelo Si')
    painel(fig, .534, '(b)   Potência entregue ao circuito')
    ax = fig.add_axes([.091,.221,.374,.60])
    m = r['silicio_iv']['mpp']
    v, j = m['V_mpp'], m['J_mpp']
    ax.set_xlim(0,.92)
    ax.set_ylim(0,50)
    ax.set_xticks(np.arange(0,.85,.2))
    ax.set_yticks(np.arange(0,51,10))
    eixos(ax, dx=1)
    ax.set_xlabel('Tensão (V)', labelpad=4)
    ax.set_ylabel('Densidade de corrente (mA/cm²)', labelpad=5, fontsize=8.6)
    ax.add_patch(Rectangle((0,0),v,j,facecolor='#D7EBF5', lw=0))
    ax.plot([0,v,v],[j,j,0],c=azul,lw=.82,ls=(0,(4,2)))
    ax.plot(m['V'],m['J_mA'],c=azul,lw=1.85)
    ax.scatter(v,j, zorder=5, color=azul, s=31, edgecolor='white', linewidth=.85)
    ax.text(v/2,25,numero(m['P_mpp']*10)+' W/m²',va='center',ha='center',
            fontsize=11,weight='bold',color=azul)
    ax.text(v/2,17,numero(v,4)+' V × '+numero(j,2)+' mA/cm²',va='center',ha='center',fontsize=8.55)
    b=fig.add_axes([.605,.221,.374,.60])
    b.set_xlim(0,.92)
    b.set_ylim(0,365)
    b.set_xticks(np.arange(0,.85,.2))
    b.set_yticks(np.arange(0,351,100))
    eixos(b,dx=1)
    b.set_xlabel('Tensão (V)',labelpad=4)
    b.set_ylabel('Densidade de potência (W/m²)',labelpad=5,fontsize=8.35)
    b.plot(m['V'],m['P_mW']*10,color=verde,lw=1.86)
    pm=m['P_mpp']*10
    b.plot([v,v],[0,pm],lw=.9,c=verde,ls=(0,(4,2)))
    b.scatter(v,pm,color=verde,s=33,edgecolor='white',linewidth=.8,zorder=5)
    b.annotate('Máximo',xy=(v,pm),xytext=(.30,pm),ha='center',va='center',
               color=verde,fontsize=9.3,weight='bold',arrowprops=dict(
               arrowstyle='-',color=verde,lw=.74,shrinkB=3.0,shrinkA=3))
    b.text(v-.027,77,numero(v,3)+' V',ha='right',va='center',color=verde,fontsize=9.25,weight='bold')
    guardar(fig,'potencia_si')


def rendimento(r):
    fig = plt.figure(figsize=(LARGURA,2.36))
    painel(fig,.016,'(a)   Efeito do hiato a 300 K')
    painel(fig,.532,'(b)   Efeito da temperatura no Si')
    a = fig.add_axes([.082,.229,.380,.594])
    d=r['limite_sq']
    a.set_xlim(.5,3.0)
    a.set_ylim(0,40)
    a.set_xticks(np.arange(.5,3.01,.5))
    a.set_yticks(np.arange(0,41,10))
    eixos(a, dx=1)
    a.set_xlabel('Hiato energético (eV)', labelpad=4)
    a.set_ylabel('Eficiência (%)', labelpad=5)
    a.plot(d['vetor_Eg'],d['vetor_eficiencia'], lw=1.85,c=verde)
    for x,y,label,tx,ty,cor in [
        (1.1,d['Ef_silicio'],'Si',.91,20.5,azul),
        (1.42,d['Ef_gaas'],'GaAs',1.64,20.5,violeta),
        (d['Eg_pico'],d['Ef_pico'],numero(d['Ef_pico'],2)+' %',2.30,36.3,verde)]:
        a.scatter(x,y, s=30,c=cor,linewidth=.7,edgecolor='white',zorder=4)
        a.annotate(label,(x,y),xytext=(tx,ty),color=cor,fontsize=9.25,weight='bold',
                   ha='center',va='center',arrowprops=dict(arrowstyle='-',
                   color=cor,lw=.74,shrinkB=3.0,shrinkA=2.2))
    b=fig.add_axes([.602,.229,.380,.594])
    temp=np.array([p['temp_C'] for p in r['degradacao_termica']])
    eta=np.array([p['mpp']['P_mpp']*1000/r['espectro']['P_in'] for p in r['degradacao_termica']])
    b.set_xlim(19,91)
    b.set_ylim(29.5,33.60)
    b.set_xticks(temp)
    b.set_yticks([30,31,32,33])
    eixos(b)
    b.set_xlabel('Temperatura da célula (°C)',labelpad=4)
    b.set_ylabel('Eficiência (%)',labelpad=5)
    b.plot(temp,eta,color=azul,lw=1.55)
    b.scatter(temp,eta, color=azul,edgecolor='white',lw=.8,s=26,zorder=4)
    for i,(t,y) in enumerate(zip(temp,eta)):
        if i==3:
            xlab=t-4
            ylab=y-.028
            align='right'
        else:
            xlab=t+3.1
            ylab=y+.18
            align='left'
        b.text(xlab,ylab,numero(y,2)+' %',ha=align,va='center',color=azul,fontsize=9,weight='bold')
    guardar(fig,'eficiencia')


def resultados_numericos(r):
    s=r['espectro']
    pin=s['P_in']
    d=r['limite_sq']
    si=r['silicio_iv']
    print(f'Irradiância integrada: {pin:.6f} W/m²')
    print('Eg (eV)   T (K)   Faces   Jsc (mA/cm²)   J0 (A/m²)   Voc (V)   Vm (V)   Jm (mA/cm²)   Pm (W/m²)   eta (%)')
    def ponto(eg, temp=300., faces=1):
        m=s['energia_fotao_eV']>=eg
        jsc=sq.q*sq.trapezoid(s['fluxo_fotoes'][m],s['lambda_nm'][m])
        j0=faces*sq.calcular_recombinacao_planck(eg,temp)
        p=sq.calcular_ponto_maxima_potencia(jsc,j0,temp)
        print(f'{eg:7.5f}  {temp:6.2f} {faces:5} {jsc/10:13.6f} {j0:12.4g} '
              f'{p["V_oc"]:10.6f} {p["V_mpp"]:9.6f} {p["J_mpp"]:11.6f} '
              f'{10*p["P_mpp"]:13.5f} {p["P_mpp"]*1000/pin:10.6f}')
    for eg in (si['Eg'],d['Eg_pico'],1.42):
        ponto(eg)
    for t in r['degradacao_termica']:
        ponto(si['Eg'],t['temp_C']+273.15)

    ponto(1.34,298.15,2)
    m=si['mpp']
    print('Fatores da eficiência no Si (%):', 100*si['Eg']*si['J_sc']/pin,
          100*m['V_mpp']/si['Eg'], 1000*m['J_mpp']/si['J_sc'])


if __name__ == '__main__':
    resultados = sq.executar_calculos(AQUI / 'astmg173.csv')
    resultados_numericos(resultados)
    dois_fotoes()
    perdas(resultados)
    potencia(resultados)
    rendimento(resultados)
