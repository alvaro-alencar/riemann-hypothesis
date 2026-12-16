# Etapa 186 — Crivo multiescala L² para a soma centrada sem suavização

16/12/2026. HEAD inicial a5fb5defe9fbe61066d450f28148825a037e5d87 (185), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af ancestral, 188 commits à frente e zero atrás. Guia 0.0.7 consultado. Relidas 34–35,38,43,48,63,78–80,106–107,156,181,184–185. A técnica multiescala já aparece em 47–48 e 80; a 79 já obtém uma fronteira de tipo logloglog/loglog para marginais squarefree suavizadas. O ganho aqui é a combinação com as novas fases recíprocas da 185 para A original, SEM liberdade de quadrados nem suavização, em toda uma faixa de intervalos curtos, e um erro arbitrário em potência inversa de log para E. Não reivindicamos prioridade científica. Dedução incondicional quanto a RH, dependente do lema de fases (3) da 185, ainda sem revisão independente integral.

## 1. Enunciado

Sejam X=n² (n real), n^(97/100)<=h<=Cn, C fixo, L=log n, ell=log L. Para M>0 fixo, tome

    K=ceil((M+5) ell/log ell),
    z=exp(L log ell/[1000(M+5) ell]),
    Q_z=prod_{p<=z}p.

A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²), A0(t) é a soma análoga sem log. Para qualquer subconjunto P dos primos <=z, seja Q=prod_{p em P}p, C_Q=zeta(2) prod_{p|Q}(1-p^-2). Uniformemente em P e h, para n suficientemente grande,

    T_A(X,h;Q)=2 C_Q h+O_{M,C}(h/L^M),
    T_0(X,h;Q)=O_{M,C}(h/L^M).                              (1)

Para o primorial completo,

    R_{Q_z}/h=O_C(L/z+n^(2/3)L/h),
    E_{Q_z}/h=2-(1/h)sum_{X<p<=X+h}log p+O_{M,C}(L^-M).    (2)

Vale a mesma segunda estimativa para a restrição de E a inteiros livres de quadrados. A escolha de z depende de M; não se afirma erro O(L^-M) para todo M com uma única constante fixa no expoente de z. A etapa 185 dava apenas O(1/(L ell²)) em (2). O novo erro é menor que qualquer potência logarítmica prescrita, com z superpolilogarítmico. Não se conclui margem estrita E/h<2. Não há limiar efetivo.

## 2. Marginal assinada de divisibilidade

Para q livre de quadrados, 1<=q<=D=floor(n^(1/100)), considere B_A(q)=sum_{X<t<=X+h,q|t} A(t). Afirmamos, para J,eps>0 fixos,

    B_A(q)=2 zeta(2)h/q²+
        O_{C,J,eps}(h tau(q)/(q L^J)+n^(19/20+eps)),
    B_0(q)=O_{C,J,eps}(h tau(q)/(q L^J)+n^(19/20+eps)).   (3)

Congele o corte d<=n e o peso w(d)=log(X/d²) (ou 1), como na 185. O custo O_C(log n) vale também ao restringir t por q, pois a estimativa do erro de congelamento é absoluta. Para cada d, q|dm equivale a q/gcd(q,d)|m. Escrevendo g=gcd(q,d), d=gr, N=n/g, obtemos a expansão EXATA da soma congelada:

    sum_{g|q} lambda(g) sum_{r<=N,(r,q/g)=1}
      lambda(r) w(gr) [floor((X+h)/(q r))-floor(X/(q r))].

A equivalência (r,q/g)=1 usa q livre de quadrados; r pode ter fatores de g. O peso log é log(N²/r²). Escolha K0=floor(n^(1/20)), e escreva beta=kT g²/(q n²), T=X ou X+h, 1<=k<=K0. Assim T k/(q r)=beta N²/r. Temos N>=n^.99, beta>=n^(-.01), beta<<n^.06, portanto c N^(-1/14)<=beta<=C' N^(1/14) com constantes fixas. Aqui .06<.99/14 e .01<.99/14. O lema (3) da 185 aplica-se à função lambda_{q/g}(r), bem como às duas classes de sinal (1_coprime +/- lambda_{q/g})/2, em caixas diádicas de N^(13/14) a N. O trecho r<=N^(13/14) custa trivialmente O(N^(13/14) log n).

Erdos–Turan nos prefixos das classes de sinal, integração de superníveis da parte fracionária e soma parcial (mesma transferência da 185) dão erro O((N/K0+tau(q) N^(13/14+eps)) log^O(1)n) por g. Vale para todos os extremos, mesmo fase inteira. N/K0<<n^.95. A soma sobre g e os fatores tau(q) são absorvidos em n^eps (cota divisora uniforme; renomear eps). Esse procedimento usa soma sobre r inteira, não uma hipótese de equidistribuição de primos.

O modo zero é h/q vezes a soma sobre g|q de lambda(g) sum_{r<=N}lambda_{q/g}(r) w(gr)/r. A seção 4 da 185 dá caudas O_J(L^-J) uniformes, pois tau(q/g)<=q<=n^.01<=N^1/4 e log N~L. No caso log, a série completa vale 2 zeta(2) prod_{p|q/g}(1+1/p); no caso sem log, zero. Para q squarefree,

    sum_{g|q}lambda(g) prod_{p|q/g}(1+1/p)
          =prod_{p|q}[(1+1/p)-1]=1/q.

Daí (3). Em particular,

    sum_{q<=D,mu²(q)=1}|B_A(q)-2 zeta(2)h/q²|
           << h L^(2-J)+n^(.96+eps),                       (4)

e idem B_0 sem principal, usando sum_{q<=D}tau(q)/q<<L². Escolher eps=1/200 deixa .965<.97. O erro (4) permite qualquer potência logarítmica com J escolhido depois de M. Não é necessário supor positividade de B_A(q).

## 3. Aproximação física de rugosidade com momento L²

Particione P em blocos P_j=(z^(2^(-j-1)),z^(2^(-j))] intersectados com P, j>=0, omitindo vazios sem renumerar. Mertens dá sum_{p em P_j}1/p<=C0 absoluto, inclusive últimos blocos. Defina r_j(t)=#{p em P_j:p|t}, k_j=2(K+j), U_j=sum_{i=0}^{k_j}(-1)^i binom(r_j,i), G_j=binom(r_j,k_j+1), I_j=1_{r_j=0}. Temos 0<=I_j<=U_j e 0<=U_j-I_j<=G_j por Bonferroni. Assim

    U=prod_j U_j, I=prod_j I_j, G=sum_j G_j prod_{i!=j} U_i,
    0<=U-I<=G.

São polinômios em divisibilidades squarefree. Coeficientes u_d de U e g_d de G em {-1,0,1}: no último, há exatamente um bloco de grau k_j+1 e todos os outros de grau <=k_i, portanto os suportes das parcelas são disjuntos. O sinal de g_d pode ser negativo (G(t) continua não negativo). Ambos têm suporte d<=z^(4K+6)<=D, pois (4K+6)log z/L -> 4/1000<.01. Isto vale uniformemente em P.

Considere o modelo auxiliar de Bernoullis independentes I_p com probabilidade 1/p. É somente uma álgebra de densidades para divisibilidade, NÃO um modelo assumido para a aritmética real. Em cada bloco, r=sum I_p, E r<=C0. Para k par, U_j=1 se r=0, zero se 1<=r<=k, e binom(r-1,k) se r>k. Portanto U_j²<=1+4^r 1_{r>=k+1} e G_j²<=4^r 1_{r>=k+1}. Para m=k+1 grande, tome a=m/(4C0)>=1 (aumentar C0 se necessário); então

    E[4^r 1_{r>=m}] <= a^-m E[(4a)^r]
                      <= a^-m exp(4a C0)
                      =(4e C0/m)^m.

Escreva eta_j=(4e C0/(k_j+1))^(k_j+1). Independência entre blocos e Minkowski L² dão

    ||G||_2 <= sum_j sqrt(eta_j) prod_{i!=j} sqrt(1+eta_i)
             << sqrt(eta_0).

As razões sucessivas de sqrt(eta_j) são <=1/2 para K suficientemente grande; o produto fica limitado, independentemente do número de blocos. Logo E G² << exp(-2K log(2K)+O(K))=L^(-2(M+5)+o(1)). A passagem aos inteiros reais é exata até erro de pisos:

    sum_{X<t<=X+h} G(t)^2
      =h sum_{d,e<=D}g_d g_e/[d,e]+O(D²)
      =h E G²+O(D²).

Não se presume g_d>=0; aplica-se módulo aos restos. Pela cota de Shiu para tau² no intervalo (veja seção 6), sum tau(t)²<<h L³ uniformemente. Como |A(t)|<<L tau(t) e |A0(t)|<=tau(t), Cauchy–Schwarz dá

    sum |A(t)|(U-I)(t)
       << h L^(5/2) [L^(-(M+5)+o(1))+D/sqrt(h)]
       =O_{M,C}(h L^-M).

O mesmo vale para A0. Isto é crucial: substituir I por U em uma soma ASSINADA requer controlar o erro com |A|, não invocar uma desigualdade unilateral de crivo.

## 4. Principal com densidade p^-2

Aplique (4) à expansão de U. O termo principal de A é 2 zeta(2) h sum_d u_d/d², o de A0 é zero. O modelo independente agora tem probabilidade 1/p², em vez de 1/p. O cálculo de seção 3 continua válido, pois a soma de probabilidades de cada bloco é ainda <=C0. Assim 0<=E(U-I)<=E G<=||G||_2<<L^(-(M+5)+o(1)). E I=prod_{p em P}(1-p^-2), de modo que sum u_d/d²=prod_{p em P}(1-p^-2)+O_M(L^-M). Conclui-se (1). Os dois modelos são distintos: p^-1 controla o erro físico absoluto; p^-2 calcula o principal assinado.

## 5. Orçamento de quadrados

Para Q_z completo, cada representação t=a²m, a>=2, (a,Q_z)=1 tem a>z. Até a<=n^(2/3), conte <=h/a²+1; acima fixe m<=O_C(n^(2/3)) e conte O_C(1) valores de a, pois h<=Cn. Assim o número de representações é O_C(h/z+n^(2/3)); cada Lambda(m)<=O(L). Isso prova a primeira estimativa (2). Não é necessário Brun–Titchmarsh. A mesma contagem domina o número de inteiros não livres de quadrados coprimos ao primorial, e Cauchy–Schwarz com sum |A|²<<h L^5 limita sua massa absoluta por

    O_C(h L^(5/2)(1/z+n^(2/3)/h)^(1/2))=O_{M,C}(h L^-M).

Como z cresce mais rápido que toda potência de L, também C_{Q_z}-1<=sum_{a>z}a^-2<<1/z. As O_C(1) casas quadradas físicas têm contribuição O(n^eps) e as potências próprias de primos na janela contribuem O_C(L²), contando O_C(1) bases por expoente. Todo primo t>X é >z. O dobramento exato da 35, após remoção de quadrados físicos, dá (2), inclusive na versão squarefree de E. Se não há primo, E/h=2+O(L^-M); o erro não tem sinal conhecido. Não há prova de Legendre, nem mesmo para n suficientemente grande.

## 6. Evidência e escopo

Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. Reine Angew. Math. 313 (1980), 161–170, https://doi.org/10.1515/crll.1980.313.161 (registro editorial conferido; texto integral indisponível). Enunciado completo conferido VISUALMENTE na p. 119 de Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf . Aplicação: g=tau², g(p^a)=(a+1)^2<=4^a, g(t)<<_eps t^eps, módulo 1, alpha=2/5, g(p)=4, portanto h>=X^.485 dá h log³ X. Entradas restantes: Mertens e lema de fases da 185, com sua derivação Tipo I/II da 184. Reconsultado Liu–Wu–Yang https://arxiv.org/abs/2109.01382 (antecedente de fases); Gorodetsky https://doi.org/10.1007/s10476-026-00178-w, publicado em 14/08/2026 (modelo de Kubilius e nível de distribuição; não foi alegada equivalência). A combinação atual não tem prioridade verificada. A comparação com 79 é interna: ali a medida era squarefree suavizada; aqui o erro de divisibilidade e a transferência são para A original sem suavização.

Código multiscale_l2_186.js executado duas vezes no V8 com saída idêntica:

    {"euler":1024,"floors":3072,"physical":3072,"patterns":4096,"local":12288,"models":8,"pairs":491352}

Testes inteiros: numerador do produto de Euler com BigInt, agrupamento pelo MDC e enumeração física independente (extremos em quartos de inteiros, peso sintético inteiro), desigualdade de Bonferroni, coeficientes com seus sinais, cotas locais do momento e expansão L² via MMC em dois modelos exatos p^-1 e p^-2. 491352 parcelas de expansão, não 491352 experimentos independentes. Orçamento dos expoentes verificado em escala 1400. Não são testes da estimativa de Shiu, do lema de fases, nem da assíntota universal. Blob do código: fe00355de1eb3353a87a4f8cb96444a43779af36 (retornado pela API ao criar o blob do código executado). Sem Lean integral ou parecer externo. Main e upstream não alterados; nenhum merge/PR/build remoto solicitado. O gargalo continua uma estimativa superior com margem estrita da massa par assinada.
