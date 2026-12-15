# Etapa 158 — Limite do principal profundo e diagnóstico por cardinalidade

15/12/2026. HEAD inicial a2c219dc74d51a3013a881ade6aa1c26d25b8b42 (157), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 150, 154, 155, 156 e 157. Não reivindicamos prioridade. Esta etapa determina o limite da expressão positiva relaxada da 155 com a densidade profunda da 156, demonstra convergência exponencial da sua série de cardinalidades e testa se a nova constante parece suficiente. O diagnóstico de exceder 2 é numérico, NÃO uma desigualdade demonstrada. A expressão não é E_Q/H.

## 1. Enunciado

Conserve z~delta log n, V=log n/loglog n, Y=exp(V), D=floor(n^.01), e G_Y(D) da 156. Defina B_deep pela fórmula explícita de B_full da 155, substituindo G(D) por G_Y(D), sem restrição d<=n^.02:
    
    B_deep = 2/G_Y(D)^2 sum_{z<p<q<=Y} (log p log q)/(pq)
                sum_{S subset (q,Y] primos} rho_S prod_{r in S}(2/r).
    
Aqui rho é a norma L1 normalizada da 155, entre 0 e 1. O resultado sobre esta expressão de Euler é incondicional:

    lim B_deep = exp(-2 gamma) sum_{k>=0} m_k,
    m_k = E ||D_{c_k} ... D_{c_1} g_a||_1,
    sum_{k>=K} m_k = O((20/21)^K).

g_a é a convolução das densidades uniformes em [-a,a] e [-1,1]; a é uniforme em (0,1); D_c f=(f(x-c)-f(x+c))/2. Os c_i são definidos por c_0=1, c_i=c_{i-1}/sqrt(U_i), com U_i uniformes independentes em (0,1), independentes de a. Essa lei é a parametrização exata da integral limite do principal, NÃO uma distribuição dos divisores de inteiros da janela.

Além de m_0=1, m_1=11/8-pi²/24=0.963766483287943... exatamente. O limite existe e é finito, ao contrário do principal sem agrupamento. Não se assume RH nem discrepância bilateral para o enunciado sobre B_deep.

## 2. Passagem ao limite com controle das duas caudas

Por Mertens e 156 §3, G_Y(D)~exp(gamma)V; produto P(q)=prod_{q<r<=Y}(1+2/r)=(V/log q)^2(1+o(1)) uniformemente q>=z. Para q pequeno, u=log q<=epsilon V, epsilon<=1/2, use o modelo de Euler da 154 §§2–3 com R=min(u^(1/4),V/u). Eventualmente R>=2; as diferenças adicionais são contrações em L1, logo agrupar todos os fatores não piora o limite E rho << R^(-1/12). A soma em p é <<u e a soma em q por blocos diádicos de u, exatamente como 154 §5, dá contribuição << (log z)^(-1/48)+epsilon^(1/12). A constante é independente de epsilon. Esta cauda pequena é controlada uniformemente antes da passagem ao limite; não se presume que a convergência de Mertens seja uniforme até u=0.

Na faixa u>=epsilon V, a massa bruta é O(log(1/epsilon)). Na distribuição auxiliar de Euler o número N de primos escolhidos acima de q é soma de Bernoulli com probabilidades 2/(r+2) e média <=2 log(1/epsilon)+O(1). Por E binom(N,K)<= (E N)^K/K!, a probabilidade N>=K é uniformemente o(1) quando K->infty com epsilon fixo. Como rho<=1, podemos primeiro restringir a cardinalidades finitas. Para cada uma, as medidas de Mertens escaladas de log p/p e log q/q convergem a medidas de Lebesgue, e 1/r acima de q converge à medida dx/x. A função rho é contínua para a>0, por continuidade em L1 de translações e das uniformes; a faixa a perto de zero tem massa O(a) no parâmetro a=log p/log q e pode ser descartada antes do limite. Empates e fronteiras de ordenação têm medida limite zero. Consequentemente, a integral para exatamente k fatores adicionais, com o fator exp(-2 gamma) retirado, é

    integral_{0<x0<x1<...<xk<1} 2 x0 dx0 prod_{i=1}^k (2 dx_i/x_i)
                               integral_0^1 rho(a;1,x1/x0,...,xk/x0) da.

Defina r_i=x_{i-1}/x_i. A medida se transforma em 2 xk dxk prod_i (2 r_i dr_i); isto segue da transformação triangular em coordenadas logarítmicas e de x0²=xk² prod r_i². A norma é invariante por escala comum, xk integra a 1, r_i=sqrt(U_i). A integral acima é m_k. Para cada epsilon, a truncagem q>=epsilon V e depois k finito converge; as caudas uniformes já provadas permitem enviar K->infty e epsilon->0 nessa ordem. Não se troca uma soma infinita de termos de Mertens sem majorante. Isso prova o limite para a expressão inteira; não há afirmação nova sobre a validade global da transferência aritmética.

## 3. Cauda exponencial no número de fatores

Use um parâmetro w>1 para inclinar a série por cardinalidade. Pela mesma integral (Tonelli, tudo não negativo), escrevendo R=1/x0,

    sum_{k>=0} w^k m_k = 2 integral_1^infty R^(2w-2) E_w rho(R) dR/R,

onde a permanece uniforme e E_w usa processo de Poisson em [1,R] com intensidade 2w db/b. Esta identidade também decorre diretamente da expansão exponencial do produto de integrais ordenadas; não exige teorema de aproximação de Poisson para primos.

Para t=3/2, v=1/t, N o número de pontos e B=2(a+1+sum b) o comprimento de suporte, a expansão de Poisson fornece

    E_w[t^N |hat g_S(xi)|²] = |hat g_a(xi)|²
        exp(2w integral_1^R (t sin²(b xi)-1) db/b).
    
O expoente é w(t-2) log R - wt integral_1^R cos(2b xi) db/b. A integral de cosseno é >=-3 para todo xi: a parte com argumento <=1 é não negativa; na parte >=1, integrar por partes limita a contribuição inferior por -3. Para xi=0 é log R. Como |hat g_a|²<=min(1,xi^-2), Plancherel dá E_w[t^N ||g_S||_2²]<<_w R^(w(t-2)). Não há truncamento em frequência no modelo contínuo. A expansão de Poisson também fornece

    E_w[v^N B]=2 R^(2w(v-1))(a+1+2wv(R-1))
                <<_w R^(1+2w(v-1)),

uniformemente em a. Cauchy-Schwarz espacial e probabilístico, seguido da média em a, dá E_w rho <<_w R^((1+w(t+2/t-4))/2). A integral que gera a série inclinada converge quando w(t+2/t)<3. Em particular w=21/20 e t=3/2 dão expoente total -1/80 na integral dR/R. Logo sum w^k m_k<infty, e a cauda é O(w^-K). A constante implícita não foi otimizada nem avaliada numericamente; isto não certifica uma aproximação da série a partir dos primeiros dez termos.

## 4. Primeiro momento exato e sinais

Para c>=1, pela sobreposição de dois trapézios da 155, rho=1-(a+1-c)_+²/(4a). Como c=1/sqrt(U), sua densidade é 2/c³ para c>=1. A perda média é

    integral_0^1 (1/(2a)) integral_1^(1+a) (1+a-c)²/c³ dc da
      = integral_0^1 [-1/2+a/4+log(1+a)/(2a)] da
      = pi²/24-3/8.
    
Usamos a série alternada de log(1+a) integrada em a (a soma absoluta dos integrais converge), sum (-1)^(j-1)/j²=pi²/12. O sinal negativo de D_c é essencial: com sinal positivo, toda norma normalizada seria 1 e a série divergiria. m_1 melhora a cota inferior 29/32 da 155, mas não prova que o novo principal supere 2.

## 5. Código executado e diagnóstico

deep_sieve_continuum_test.js, commit 9bffa2f8d93dc77b4480dd54a98df835171b5e90, blob ea6576f6a0b0e1a140f70c7b80eb83327d3c216f, recuperado e comparado integralmente. A norma é calculada por integração de funções afins por partes, incluindo cruzamentos internos de zero. 1845 comparações com área racional BigInt em logs sintéticos inteiros (615 identidades de três âncoras verificadas exatamente), erro máximo observado zero na comparação em ponto flutuante; 1800 testes de contração adicionais em ponto flutuante. Monte Carlo determinístico: duas sementes (15801,15802), 4096 amostras para cada k=0,...,9, total 81920 avaliações principais.

k | seed 15801 | seed 15802
---|---:|---:
0 |1|1
1 |0.96388021|0.96466942
2 |0.96295716|0.96346126
3 |0.91577358|0.91525559
4 |0.84298386|0.84127515
5 |0.75924974|0.75940086
6 |0.68740835|0.68698433
7 |0.62227998|0.62164630
8 |0.56235099|0.56323473
9 |0.51474862|0.51689057

Parciais multiplicadas por exp(-2 gamma), até k=7: 2.1292770044 e 2.1286969807; até k=9: 2.4688183868 e 2.4691921695. A cauda verdadeira é não negativa, mas as parciais COMPUTADAS não são cotas inferiores certificadas. PRNG com sementes fixas e ponto flutuante não constitui prova probabilística de erro nem integração intervalar. Não se mediu E_Q, J ou a densidade de fatores na janela. A concordância das sementes e do primeiro momento exato é evidência diagnóstica, não certificação.

Fonte primária: Rosser–Schoenfeld, Approximate formulas for some functions of prime numbers (1962), p.68 eqs. (2.30)-(2.32), https://doi.org/10.1215/ijm/1255631807 ; texto de p.68 recuperado em https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=5 . A abertura integral e a tentativa de screenshot falharam nesta rodada; não alegamos inspeção visual. As fórmulas auxiliares de Poisson foram derivadas pela expansão em cardinalidades; a parte finita de Fourier reutiliza o lema da 154.

## 6. Decisão e limites

O fator exp(-2 gamma) da 156 pode não bastar: a evidência para oito cardinalidades já sugere ultrapassar 2. A decisão é não gastar novas rodadas apenas aumentando o nível D ou o número de âncoras sob o mesmo relaxamento positivo. O próximo teste rigoroso é certificar por integração com erro controlado uma parcial suficiente OU reduzir o principal retendo a paridade e a estrutura dos fatores residuais. Não declaramos uma nova obstrução rigorosa de valor >2 nesta etapa. Não se obteve ganho em R_Q, na desigualdade global E_Q/H<2, certificação Lean, prioridade ou revisão independente. Legendre e RH permanecem em aberto. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa.
