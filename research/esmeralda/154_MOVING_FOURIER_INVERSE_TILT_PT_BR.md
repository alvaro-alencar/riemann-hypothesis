# Etapa 154 — Corte móvel subexponencial por Cauchy–Schwarz inclinado

15/12/2026. HEAD inicial 69ab5a7a0ec5a19571b6b80be085952e1cdf852d (153); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 149, 150, 152 e 153. Sem reivindicação de prioridade. O ganho aritmético abaixo é condicionado à validade da estimativa bilateral uniforme POR COMPONENTE da 149 (e à identidade de agrupamento da 152); não assume RH. O lema probabilístico-finito de Fourier é incondicional.

## 1. Enunciado

Mantenha H=2n+1, N=n+1, L=log n, ell=log L, z~delta L, Q_z primorial, Y=exp(V), V=L/ell², D=floor Y, a0=1/50, W e A(t) da 150. Agora Z=exp(L/ell³)=Y^(1/ell). Seja J(Z) a soma W(t)|A(t)| sobre t squarefree de paridade par, omega(t)>=4, coprimos a Q_z na janela aberta, com segundo menor primo q<=Z. Então, sob a estimativa bilateral interna explicitada abaixo,

    J(Z)/H <<_delta (loglog n)^(-1/48).

É uma taxa assintótica pontual, não limiar numérico efetivo. Z excede toda potência fixa de log n. Não cobre q>Z, repetidos ou E_Q total. O ganho vem da combinação de dois passos: momento inverso de suporte e escolha de escala dependente de q.

## 2. Lema finito uniforme

Escreva u=log q. Para 2<=R<=u^(1/4), selecione independentemente os primos q<r<=q^R com pi_r=2/(r+2); N_R número escolhido, b_r=log r/u em [1,R]. Esta é a distribuição auxiliar exata de Euler, não distribuição de fatores de t. Para a=log p/u em (0,1], use g0 densidade trapezoidal de massa 1, convolução das uniformes em [-a,a] e [-1,1]. Para cada escolhido aplique D_b g=(g(x-b)-g(x+b))/2; g_S é o resultado. Sinal menos de lambda(r) essencial. rho=||g_S||_1<=1 e comprimento de suporte <= B=2(a+1+sum_{r em S} b_r). Fourier com e^(-i xi x): |hat g_S|²=|hat g0|² prod sin²(b_r xi), |hat g0|²<=min(1,xi^-2).

Usamos t=3/2, v=1/t=2/3. Pelo produto finito,
    E[t^N_R |hat g_S(xi)|²] = |hat g0(xi)|² prod_r (1+pi_r(t sin²(b_r xi)-1)).
O log do produto é sum_r 2(t sin²-1)/r+O(1/q), uniformemente (q grande), por expansão de log e pi_r=2/r+O(1/r²).
Mertens, na forma sum_{p<=x}1/p=loglog x+C+O(1/log x), implica para 1<=b<=R a cumulativa sum_{q<r<=q^b}1/r=log b+O(1/u), uniformemente sem dependência de R. Por integração de Stieltjes, para f(b)=t sin²(b xi)-1 o erro é O_t((1+|xi|R)/u). No intervalo |xi|<=R², isto é O(1) (de fato O(u^-1/4)). A integral principal vale (t-2)log R - t integral_1^R cos(2b xi) db/b. A integral de cosseno é >=-3 uniformemente, pela integração por partes da 153. Logo o produto <=C R^(t-2) nessa região.

Fora de |xi|<=R², limite bruto prod(1+pi_r(t-1)) << R^(2(t-1)), novamente Mertens e log(1+x)<=x. A integral do envelope xi^-2 na cauda é 2/R². Como 2(t-1)-2 <= t-2 para t<=2, Plancherel e Tonelli dão, uniformemente em q,R,a,
    E[t^N_R ||g_S||_2²] << R^(t-2).

## 3. Momento inverso do suporte (sem excluir a cauda inferior de cardinalidade)

A identidade finita, por independência, é
    E[v^N_R B] = 2 prod_r (1+(v-1)pi_r)
                * (a+1 + sum_r b_r v pi_r/(1+(v-1)pi_r)).
O produto é << R^(2(v-1)) por expansão log e Mertens, e sum b_r/r=1/u sum_{q<r<=q^R}log r/r << R pela outra fórmula de Mertens. Como o denominador é >=v>0, obtemos E[v^N_R B]<<R^(1+2(v-1)).
Cauchy–Schwarz espacial seguido do probabilístico, com pesos recíprocos, fornece
    E rho <= E sqrt(B ||g_S||_2²)
           <= sqrt(E[v^N_R B] E[t^N_R ||g_S||_2²])
           << R^((t+2/t-3)/2)=R^(-1/12).
Não há fator sqrt(log R), nem exclusão de N_R pequeno. O ótimo desta expressão é t=sqrt(2), mas escolhemos t racional para testes exatos. A melhora é quantitativa em R e uniforme na faixa indicada. A cota do momento bruto não basta sozinha: os pesos inversos nos dois fatores são essenciais.

Se preservamos somente as primeiras M=ceil(4 log R) escolhas, o cancelamento adicional é uma contração L1. No evento N_R<=M, as primeiras min(M,|S_total|) escolhas em (q,Y] contêm S_R, se q^R<=Y. Fora dele use rho<=1 e
    P(N_R>M) <= 2^(-M) E[2^N_R] << R^(2-4 log 2).
Como 4 log 2-2>1/12, segue E_q[rho_j]<< R^-1/12, j=min(2+M,2+|S_total|). Não há dependência de p/q na constante. 

## 4. Uniformidade do agrupamento aritmético: hipótese e contabilização

Para q<=Z, escolha R(q)=min((log q)^(1/4), V/log q). Para n grande R>=2 e q^R<=Y. M<=ceil(log V)=O(ell), m=2+M. Retome a cauda d>n^a0 da 150: o corte d é o produto de todos os fatores <=Y, logo a cauda permanece O(L^(-C)) para todo C fixo por Shiu e Cauchy–Schwarz, sem depender de Z. 

No restante d<=n^a0, preserve j=min(m,omega(d)) primeiras âncoras. F_j é soma assinada de 2^(j-2) translações do trapézio T da 152, cada qual com quatro vértices. Portanto superníveis de |F_j| têm O(2^m) componentes (em cada segmento afim há no máximo duas); altura <=2^(m-1) log p <=2^m L. Suporte em [-log e,log e], e produto das j âncoras. Para um divisor k da parte restante d/e e um intervalo (l,h) desse suporte, ponha x=log(k² U/((d/e) V_rest)), U V_rest=t/d. Resolvendo U=sqrt(t) exp(x/2)/(k sqrt(e)), a banda externa é
    R_l=n exp(l/2)/(k sqrt(e)), B_h=N exp(h/2)/(k sqrt(e)).
Em particular R_l>=n/(k e)>=n/d, B_h<=N/k<=N. A largura log é (h-l)/2+log(N/n). Usamos exclusivamente a banda correta da segunda fórmula; a primeira expressão não é necessária. 

Hipótese interna: a estimativa bilateral da 149, seção 3, vale com constante absoluta por banda/intervalo de U e subintervalo de t, para d<=n^a0, R_l>=n/d, B_h<=N, D<=n^.01: principal H log(B_h/R_l)/(d G(D)^2), discrepância O(D^4 n^(7/8) log(2n)). Integração dos superníveis de W custa apenas sua altura limitada. A estimativa da 149 foi formulada nesses parâmetros, não depende do número de âncoras, mas não foi auditada independentemente. 

Assim integrar superníveis de |F_j| custa no máximo O(4^m L) em multiplicidade x altura. A discrepância total, usando <=n^(2a0) pares d,k, dividida por H, é O(4^m n^(-9/200) L²)=o(L^-C) para todo C fixo, pois 4^m é potência fixa de L. A fronteira extra log(N/n) multiplicada pela mesma multiplicidade x altura, somada com peso 1/(d G(D)^2), é O(4^m L³/n): basta sum_{d sf, P^+(d)<=Y} 2^omega(d)/d << L². A integral principal de largura é ||F_j||_1/2. Isto torna explícito o crescimento das constantes O_m da 152; não se substitui m fixo por m móvel sem contabilização.

O mesmo relaxamento POSITIVO da 152 dá
    J(Z)/H <= 2/G(D)^2 sum_{z<p<q<=Z} (log p log q)/(pq) P(q) E_q[rho_j] + o(L^-C),
com P(q)=prod_{q<r<=Y}(1+2/r). Não é necessária nenhuma uniformidade nova no crivo além da hipótese por componente. 

## 5. Somar as escalas em vez de usar o pior q

P(q)/G(D)^2 << 1/(log q)^2 uniformemente q<=Z, pela 150; sum_{z<p<q} log p/p << log q. Portanto o principal é
    << sum_{z<q<=Z} (1/q) [ (log q)^(-eta/4) + (log q/V)^eta ], eta=1/12,
pois min(A,B)^-eta<=A^-eta+B^-eta. Por Mertens, cada bloco 2^j log z < log q <=2^(j+1)log z tem soma de 1/q O(1). Somar a primeira parcela geometricamente a partir de log z, e a segunda geometricamente de cima para baixo a partir de log Z=V/ell, dá
    << (log z)^(-eta/4)+(log Z/V)^eta << ell^(-1/48).
O erro é uniforme em n; não há ordem de limites dupla nem fator log K(n) aplicado ao pior q. Como W|A|>=0, a conclusão vale para a subclasse inteira, sem supor cancelamento entre seus t. A transferência permanece condicionada à hipótese interna por componente, enquanto seções 2–3 são incondicionais.

## 6. Testes e fontes

Código moving_fourier_inverse_tilt_test.js executado em V8 nesta rodada. Resultado: {"configurations":60,"subsets":40950,"identities":180,"cs":60,"diagnostics":[[16,4.404969,54.830373],[64,28.781742,52.501475],[256,49.310069,50.322665],[1024,48.280518,48.280527]]}. Para cada configuração de até 12 primos, enumera todos os subconjuntos: três identidades exatas BigInt (produto de v^N, suporte inclinado, produto de Fourier com sin² sintético racional) e Cauchy–Schwarz ponderado exato. O diagnóstico final integra em ponto flutuante a majorante em escala logarítmica; não é medição de E_Q, teste de Mertens oscilatório real ou certificação da discrepância.

Fontes primárias conferidas visualmente: Rosser–Schoenfeld, Approximate formulas for some functions of prime numbers (1962), p.68, eqs. (2.30)–(2.31), https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf (suficiente a forma mais fraca de Mertens já derivada na 150); Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (teorema de Shiu). Não se usa RH.

## 7. Decisão e limites

A escolha adaptativa R(q), combinada com o momento inverso, substitui o corte polilogarítmico fixo por Z=exp(L/ell³). Restam q>Z, os núcleos repetidos e R_Q; a região q perto de Y não possui escala R crescente dentro de (q,Y]. Não há cota global E_Q/H<2, revisão independente, Lean, limiar efetivo ou prova de Legendre/RH. Não há força, merge, PR upstream ou build remoto solicitado.
