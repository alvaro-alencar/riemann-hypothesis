# Etapa 46 — Crivo de Bonferroni truncado: fronteira quase polinomial

10/12/2026. Base 75a6a19dc2144e6bd8637de8fdaf4bf3fe5d5916, Etapa 45, lida com a Etapa 44. Proposição analítica em texto, incondicional quanto a RH, sujeita a revisão independente; não é demonstração de Legendre nem reivindicação de prioridade. Mudança efetiva de método: truncar inclusão-exclusão pelo número de primos e controlar a cauda também na energia assinada. O argumento final não precisa de Kátai; basta Cauchy-Schwarz com a densidade dos rugosos.

## 1. Proposição

Mantenha X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora, A(t)=sum_{d|t,d²<t}lambda(d)log(t/d²), L=log log n. Para n suficientemente grande, defina

    z=exp(log n/(10^6 L)), Q=prod_{p<=z}p, rho=prod_{p<=z}(1-1/p),
    F_z(n)=sum_t mu²(t)1_{(t,Q)=1} W(t) A(t).

Afirmamos

    F_z(n)=2H+O(H L/log n).

A fronteira z=n^(1/(10^6 L)) supera qualquer potência fixa de log n, mas é n^o(1), não n^c para c fixo. As constantes numéricas são conservadoras e o resultado não dá limiar efetivo prático. O módulo Q integral já não é polinomial; somente os divisores usados na expansão física serão pequenos. Mertens para primos dá rho asymp 1/log z=10^6 L/log n.

## 2. Redução aos pares e cauda de quadrados

Escreva r_z(m)=1_{(m,Q)=1}, f(u)=mu(u)r_z(u). Na janela aberta, o divisor curto d satisfaz d<=n, o complementar v>n. Para t livre de quadrados lambda(d)=mu(d), logo F_z coincide, salvo contribuições de t rugosos não livres de quadrados, com

    G=sum_{u<=n} f(u) sum_{v>=1} r_z(v) W(uv) log(uv/u²).

Toda contribuição extra tem t divisível por p² com p>z. O número de inteiros assim é O(H/z+n^(2/3)), contando múltiplos de s² para z<s<=n^(2/3) e, para s maior, fixando o cofator m<=O(n^(2/3)); a janela admissível de s tem comprimento <=1. A contribuição absoluta por t é O(tau(t)log n). Shiu (módulo 1, H>=X^(1/3), g=tau², g(p^j)<=(4)^j, g(t)<<_eps t^eps) dá sum tau²(t)<<H(log n)^3. Cauchy-Schwarz torna o erro o(H(log n)^-A) para qualquer A fixo, pois z cresce mais rápido que toda potência logarítmica. Não é preciso expandir os quadrados a² nem gcd(u,v) nessa faixa de rugosidade.

## 3. Bonferroni: truncagem física de inclusão-exclusão

Escolha K=2 ceil(100 L) (par), D=n^(1/1000). Para n grande, z^(K+1)<=D. Para e|Q, escreva omega(e) para o número de primos distintos. Ponha

    R_K(v)=sum_{e|Q,e|v,omega(e)<=K}mu(e).
    
Para m=omega(gcd(v,Q)), a soma parcial binomial é 1 se m=0; se m>0, vale (-1)^K binom(m-1,K) com a convenção usual de zero. Portanto 0<=R_K(v)-r_z(v)<=binom(m,K+1), e o erro se anula salvo m>=K+1. Substituir r_z(v) por R_K(v) em G NÃO é uma desigualdade para G, pois f tem sinais. Controlamos o erro absoluto.

Seja M_z=sum_{p<=z}1/p<=2L para n grande. O conjunto afetado de t na janela possui algum divisor e|Q com omega(e)=K+1. Cada e<=D, e a soma dos seus recíprocos é <=M_z^(K+1)/(K+1)! <=(2 exp(1)L/(K+1))^(K+1)<< (log n)^-500, por k! >= (k/exp(1))^k. A união de múltiplos tem cardinal <=H(log n)^-500+D. Por t, o erro é <=C tau(t)^2 log n, pois binom(m,K+1)<=tau(t) e há <=tau(t) escolhas de u. Shiu para tau^4 (g(p^j)<=(16)^j) dá sum tau^4<<H(log n)^15. Cauchy-Schwarz mostra erro O(H(log n)^-240+n^((1+1/1000)/2)(log n)^(17/2))=o(H/log n).

Consequentemente

    G_K=sum_{u<=n}f(u) sum_{e|Q,omega(e)<=K} mu(e)
                    sum_{j>=1}W(uej)log(uej/u²)

difere de F_z por o(H/log n). O número de e efetivamente usados é <=D, sem hipótese de que tau(Q)=n^o(1).

## 4. Modo zero: Möbius rugosa e cauda de Rankin

Seja delta_K=sum_{e|Q,omega(e)<=K}mu(e)/e. A diferença para rho é limitada por

    sum_{e|Q,omega(e)>K}1/e <= 2^(-K) prod_{p<=z}(1+2/p)
                             << (log n)^(-130),

por Mertens (M_z<=2L, K>=200L; 200 log 2-4>130).

A série de Dirichlet de f é 1/zeta(s) prod_{p<=z}(1-p^-s)^-1, com valor 0 e derivada 1/rho em s=1. Para justificar a truncagem em n com Q enorme, escreva f=mu*1_smooth(z), sendo smooth todos os fatores <=z. Para y>=n/2, divida a convolução em r<=sqrt y e r>sqrt y. A primeira parcela é O(y log z exp(-c sqrt(log y))) pela cota clássica de Mertens para mu e produto em s=1. Para a segunda, use eta=1/log z; então

    sum_{r smooth,r>sqrt y}1/r <= y^(-eta/2) prod_{p<=z}(1-p^(-1+eta))^-1
                               << y^(-eta/2)(log n)^12.

De fato p^eta<=exp(1), o fator p=2 é limitado para z grande, e para p>=3, -log(1-p^(-1+eta))<=2 p^(-1+eta) para n grande; M_z<=2L dá expoente <=4 exp(1)L<12L. Portanto

    |sum_{u<=y}f(u)| << y log z exp(-c sqrt(log y)) + y^(1-eta/2)(log n)^12.

Para cada n fixo a estimativa justifica convergência das séries em 1 e derivação pelo limite s->1+ (soma parcial e convergência dominada). Uniformemente, as caudas a partir de n de sum f(u)/u e sum f(u)log u/u são O((log n)^-100): integrar o segundo termo em y fornece fatores O(eta^-1 log n+eta^-2), e n^(-eta/2)=exp(-500000 L). O primeiro termo é menor que qualquer potência negativa de log n. Usamos apenas o limite clássico incondicional de Mertens para mu, não RH. Fonte primária consultada: Lee e Leong, https://arxiv.org/abs/2208.06141 (resumo dos limites explícitos incondicionais; não usamos constantes numéricas).

Poisson em j (estendendo a soma a todos os inteiros, já que W anula fora da janela positiva) dá modo zero

    H delta_K sum_{u<=n} f(u)/u [J-2log u],
    J=integral_0^1 w(v)log(X+Hv)dv=2log n+O(1/n).

Com a derivada e caudas acima, o termo é 2H delta_K/rho+O(H(log n)^-90)=2H+O(H(log n)^-90). O erro de delta_K/rho é absorvido, pois rho asymp 1/log z.

## 5. Energia assinada da expansão truncada

Escreva g_u(v)=w(v)log((X+Hv)/u²), x=R/H em bloco u~R<=n, L_R=1+log(n/R). Os modos de Poisson têm amplitude mu(e) H/(eu) ghat_u(hH/(eu)), fase exp(-2pi i(h/e)X/u). Para frequência racional nu=h/e=j/d reduzida, d>0, agrupamos com corte comum |nu|<=B, como na Etapa 44. O coeficiente é

    alpha_K(d)=sum_{e|Q,d|e,omega(e)<=K}mu(e)/e.

Para a expansão completa alpha(d)=mu(d)/d prod_{p<=z,p não divide d}(1-1/p) (d|Q), e

    sum_d d alpha(d)^2=prod_{p<=z}(1-1/p+1/p²) asymp rho.

O produto completo é usado SOMENTE numa identidade algébrica de energia, não na soma física de Fourier. Controle da cauda: seja c(d)=alpha(d)-alpha_K(d). Expandir e majorar módulos fornece

    sum_d d |c(d)|² <= sum_{e,f|Q,omega(e),omega(f)>K} sigma(gcd(e,f))/(ef)
      <= 2^(-K) sum_{e,f|Q} 2^omega(e) sigma(gcd(e,f))/(ef)
      = 2^(-K) prod_{p<=z}(1+5/p+2/p²)
      << (log n)^-120.

Os quatro estados locais (p em nenhum, apenas e, apenas f, ambos) contribuem 1, 2/p, 1/p, 2(p+1)/p². Com M_z<=2L, 200 log 2-10>120. Segue sum_d d alpha_K(d)^2<<rho, por |a-b|²<=2|a|²+2|b|². Essa etapa preserva o fator decrescente de energia apesar de não expandir todos os divisores de Q.

Como w,w' se anulam nos extremos, duas integrações por partes e uma terceira para controlar a derivada de Fourier dão, como na Etapa 44,

    sup|a_nu|+var(a_nu) << |alpha_K(d)| L_R/x (1+|nu|/x)^-2.

A variação é em u no bloco, com H/X=O(1/n) e derivadas em u de ordem 1/R. Somar os quadrados dos supremos sobre numeradores, usando sum_{j!=0}(1+|j|/(dx))^-4 <= 2dx/3, fornece a energia diagonal O(V_R), V_R=L_R² H rho/R.

## 6. Controle físico de correlações: sem dilatações primas

Escolha B=floor(n^(1/200)), corte u<=n^(1-1/30) para a região pequena. A cota Fourier de segunda ordem por e e u é O((eu/H)(1+log(n/u))) para a soma dos modos não nulos. Somando os e<=D e u pequenos, dá O(n^(1-2/30+2/1000+o(1))). A cauda alta |h/e|>B por e custa O(n/B), após somar u<=n (a soma h^-2 cancela e com o corte eB). O total é O(n^(1-1/200+1/1000)). Ambos o(H/log n).

Em blocos restantes R>=n^(1-1/30)/2, seja Z(u) a soma truncada dos modos não nulos. O número de modos antes de agrupar é O(D² B), pois e<=D e |h|<=eB. Para duas frequências diferentes, Delta=|h/e-j/f| satisfaz D^-2<=Delta<=2B. A fase da correlação em u~R tem segunda derivada de módulo comparável a X Delta/R³, e o teste de van der Corput dá

    |sum exp(2pi i X Delta/u)| << sqrt(X Delta/R)+sqrt(R³/(X Delta))
       << n^(1/2+(1/200+1/30)/2)+n^(1/2+1/1000).

O limite vale em subintervalos; soma parcial do produto de amplitudes custa O(n^(2/30+o(1))) (cada amplitude e sua variação são O(L_R H/R)). O total de pares de modos é O(D^4 B²). Os expoentes resultantes são ambos menores que 0.61, com folga; portanto todo erro não ressonante por bloco é O(n^(0.61+o(1))). A diagonal, agrupada ANTES de majorar, vale O(R V_R). Como R V_R>=H rho, temos

    sum_{u~R}|Z(u)|² << R V_R.

Não usamos Kátai: a pequena densidade dos rugosos já fornece a segunda economia. Para N=floor(2R), Bonferroni par implica

    sum_{u<=N}|f(u)|² <= sum_{u<=N}r_z(u)
      <= sum_{e|Q,omega(e)<=K} mu(e) floor(N/e)
      = N delta_K + O(D) << R rho.

O erro D é absorvido pois R>=n^(29/30)/2 e rho asymp 1/log z. Cauchy-Schwarz dá

    |sum_{u~R}f(u)Z(u)| << L_R sqrt(R H) rho.

Somar os blocos (sum sqrt R (1+log(n/R))<<sqrt n) produz O(H rho). Com os erros físicos e modo zero, F_z=2H+O(H rho), como afirmado. Nenhum controle de Möbius em intervalo curto é pressuposto. Fontes: Shiu conforme enunciado reproduzido por Nair–Tenenbaum, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2, p.8, https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf . Ambas as páginas conferidas visualmente nesta rodada. As identidades de Bonferroni e energia são derivadas acima, não atribuídas a esses autores.

## 7. Consequência e limite

Para t livre de quadrados, a projeção ímpar de A(t) é log t se t primo, 0 nos demais (Etapa 35). Logo F_z = S'_n + E_z^sf, com S'_n massa de primos e E_z^sf parcela de paridade par rugosa. Subtraindo F_1 da Etapa 42/44, a contribuição ASSINADA de compostos livres de quadrados que possuem fator <=z é O(H/sqrt L)=o(H). A fronteira avança de um múltiplo de log n (Etapa 45) para n^(1/(10^6 log log n)). Em eventual lacuna, o setor restante satisfaz E_z^sf/H=2+O(L/log n). Não demonstramos que E_z^sf/H seja uniformemente <2. O erro melhorado refere-se ao total F_z, não à parcela par isolada.

O método não alcança z=n^c fixo: K~200L tornaria z^K maior que qualquer nível polinomial fixo. A truncagem de Bonferroni por número de primos foi escolhida para controlar simultaneamente a cauda de energia e a massa física absoluta, não como crivo ótimo. Para o salto seguinte é preciso explorar crivos com truncagem por tamanho (Rosser, Selberg ou outra decomposição) e controlar seus efeitos assinados; um erro relativo constante para a contagem de rugosos não basta automaticamente para a soma assinada. Legendre e RH continuam em aberto. Originalidade, revisão independente, Lean e limiar efetivo pendentes.

## 8. Testes executados

O corpo da função run em truncated_bonferroni_test.js foi executado em V8 antes da publicação; o código é a representação textual da função executada. Não houve execução Node separada. Grupos de verificações finitas aprovados: 5. Identidades binomiais: 168; configurações de energia exata BigInt: 35; frequências racionais: 532; contagens de coprimos: 12; inteiros livres de quadrados rugosos na comparação por pares: 1266. Também se verificou o orçamento de expoentes e o produto local inclinado. Os testes são finitos, não certificam limites assintóticos nem originalidade. Sem PR, merge ou build remoto solicitado; main preservada. A atualização será feita sem force e a leitura do commit verificará os textos.
