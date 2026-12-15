# Etapa 155 — Obstrução quantitativa mesmo com todas as âncoras abaixo do corte

15/12/2026. HEAD inicial cd8e5fce936165a2db8138b309e030c6152cf652 (154); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 149, 150, 152, 153 e 154. O resultado é NEGATIVO sobre o principal relaxado do método de crivo, não sobre E_Q ou a conjectura. Não reivindicamos prioridade científica.

## 1. Enunciado preciso

Mantenha L=log n, ell=log L, z~delta L, Y=exp(V), V=L/ell², D=floor Y, G(D)=sum_{d<=D} mu²(d)/phi(d). Considere a extensão do principal não negativo da 152/154 a todos z<p<q<=Y, agrupando inclusive TODOS os fatores até Y, com o mesmo relaxamento positivo que descarta condições sobre os fatores acima de Y. Para S subconjunto dos primos q<r<=Y, a=log p, b=log q, F_S obtido de T(x)=max(0,min(2a,a+b-|x|)) pela aplicação sucessiva de F(x-c)-F(x+c), c=log r, e rho_S=||F_S||_1/(2^(2+|S|)ab). Defina explicitamente

    B_full = 2/G(D)^2 * sum_{z<p<q<=Y} (ab)/(pq)
                       * sum_{S} rho_S prod_{r in S}(2/r).

Então, incondicionalmente como afirmação sobre esta expressão,

    liminf_{n->infty} B_full >= 49/24 = 2.041666666...

A tese vale também se retivermos no principal a condição d=pq prod S<=n^(1/50): todos os termos usados na prova têm |S|<=2 e d<=Y^4<=n^(1/50) eventualmente. Não usamos nem validamos a estimativa bilateral de 149. Não afirmamos que B_full seja uma cota superior válida de J para todos os q sem revisar a uniformidade dos erros; mostramos que MESMO SE essa extensão for justificada, seu valor não é pequeno o bastante para fechar o orçamento 2. Trata-se da fórmula relaxada específica, não de uma impossibilidade para todo crivo.

## 2. Geometria exata e sinais

T tem área 4ab. Com um terceiro log c>=b, as duas translações T(x-c), T(x+c) se sobrepõem em [-h,h], h=(a+b-c)_+, e seu mínimo no intervalo é h-|x| (porque h<=a<=b e c>=b). A área do mínimo é h². Portanto

    rho_{c} = 1 - h²/(4ab) >= 1 - a/(4b),

e rho_c=1 se c>=2b. O sinal menos, vindo de lambda(r)=-1, é essencial. Para quatro âncoras com último log e>=3c, os suportes das duas cópias de F_c são disjuntos (e>=a+b+c). Logo rho_{c,e}=rho_c. Se simultaneamente c>=2b e e>=2c, os dois passos têm suportes disjuntos, pois a+b<=2b<=c; nesse caso rho_{c,e}=1. NÃO se pode supor disjunção apenas por e>=2c sem controlar o primeiro intervalo: a+b+c pode exceder 2c. Esse cuidado evita uma cota inferior falsa.

Todas as normas são não negativas; podemos descartar outros S para obter uma cota inferior. Para cada configuração, a norma normalizada não cresce com a aplicação das diferenças adicionais, por desigualdade triangular. Assim o agrupamento completo é o melhor possível dentro da família de agrupamentos parciais seguida do mesmo relaxamento de Euler (não estamos comparando com outros métodos de crivo ou cancelamento entre t).

## 3. Massas limites de cardinalidade e lacunas

A fórmula de Mertens, incondicional, fornece
    sum_{r<=x} log r/r=log x+O(1),
    sum_{r<=x} 1/r=loglog x+C+O(1/log x).
Além disso G(D)=log D+O(1)~V. Derivação independente: escreva g(d)=mu²(d)/phi(d)=(h * (1/id))(d), com h multiplicativa, h(p)=1/[p(p-1)], h(p²)=-1/[p(p-1)], h(p^j)=0 para j>=3. A soma absoluta de h(d)(1+log d) converge por produto de Euler e soma de log p/p². A soma de h(d) vale 1 pois os dois termos locais se anulam. Usar a soma harmônica no convoluto dá G(D)=log D+O(1).

Fixe epsilon>0 e restrinja inicialmente b>=epsilon V. Como log z/V->0, uniformemente nesta faixa, a soma em p de a/p é b-log z+O(1)~b, e a soma de a²/p é (b²-(log z)²)/2+O(b), por soma parcial. Logo substituir rho_c pela cota 1-a/(4b) produz, após a soma em p, uma fração 7/8+o(1) da massa; nos casos c>=2b a fração é 1. O mesmo vale para rho_{c,e} onde e>=3c. Esta passagem é uniforme e não pressupõe independência aritmética dos fatores de t.

Defina a massa M_k(g_1,...,g_k) sem rho, com EXATAMENTE k escolhas adicionais e restrições c_i>=g_i c_{i-1}, c_0=b, g_i>=1 fixos. A massa é o principal 2/G(D)^2 somado somente sobre esses conjuntos. Para k=0,1,2, a convergência das medidas de Mertens nas escalas b/V,c_i/V em [epsilon,1] permite integrar:
    2 x_0 dx_0 prod_{i=1}^k (2 dx_i/x_i),
    0<x_0<=1, g_i x_{i-1}<=x_i<=1.
Com epsilon fixo, as medidas de log p/p normalizadas e de 1/p convergem uniformemente em intervalos compactos pelas duas fórmulas acima; o produto tem convergência fraca, e as fronteiras dos domínios de lacunas têm medida limite zero. A soma em p já foi avaliada uniformemente. O caso g_i=1 usa primos estritamente ordenados; os empates têm medida limite zero. Por não negatividade, para a cota inferior basta deixar epsilon->0 DEPOIS do liminf, não se exige controlar a cauda b/V->0 para uma igualdade de limites.

Para integral sem lacunas, fixe x_0, use a integral ordenada de k cópias de 2 dx/x, e substitua u=-log x_0:
    integral_0^infty 2 exp(-2u) (2u)^k/k! du = 1.
Para lacunas, a transformação y_j=x_j prod_{i=j+1}^k g_i (0<=j<=k) bijeta a região na região ordenada sem lacunas; dx_i/x_i não muda, x_0 dx_0 recebe fator (prod g_i)^(-2). A massa limite do integral é, portanto, 1/(prod g_i)^2. A fórmula usa apenas a distribuição do principal positivo, não uma lei de Poisson para fatores de inteiros na janela.

## 4. Contabilidade sem dupla contagem

As três cardinalidades são disjuntas:
- k=0: rho=1, massa inferior 1.
- k=1: base 7/8 de M_1(1), e complemento 1/8 de M_1(2), que tem rho=1. Total >=7/8+1/(8*4)=29/32.
- k=2: use região A={e>=3c}, massa M_2(1,3)=1/9, e subregião A interseção C={c>=2b,e>=3c}, massa M_2(2,3)=1/36. Na primeira a fração é pelo menos 7/8, na interseção é 1. Use também C\A, onde C={c>=2b,e>=2c}, massa M_2(2,2)-M_2(2,3)=1/16-1/36 e rho=1. Não contamos a interseção duas vezes. O total é >=7/(8*9)+1/(8*36)+1/16-1/36=13/96.

Em cada caso primeiro integre na faixa epsilon, depois deixe epsilon->0; diferenças de massas em C\A são diferenças de integrais truncadas, logo não se subtraem dois liminf sem justificativa. Somando:
    1 + 29/32 + 13/96 = 49/24 > 2.

A obstrução aparece no próprio principal com até quatro primos abaixo de Y, inclusive antes de somar repetidos e quadrados próprios. Não contradiz a 154: ali q<=exp(V/ell), aqui a massa decisiva está em escalas b/V positivas. Também não contradiz a 152, que tinha m fixo e K->infty: agora mesmo o agrupamento integral abaixo de Y sofre uma fronteira.

## 5. Evidência executada

Código collective_cutoff_obstruction_test.js, commit 6dbe7a8e67e4f2efca08e69d91b64124a6db0960, blob 6dd8ec23b05e9d5fdfa4efda83d1dbd00589d3b4. Executado em V8 nesta rodada antes da publicação:
    three=2240, four=6930, quadrature=7, maxError=4.166670186656063e-8.
O teste de área integra exatamente a norma L1 de funções afins em células de extremos inteiros, incluindo cruzamentos interiores, com numeradores e denominadores BigInt. Verifica a fórmula de três âncoras e 6930 configurações de disjunção de quatro âncoras (logs sintéticos inteiros, não primos reais). Sete integrais de massa foram verificadas numericamente por ponto médio; a prova da fórmula é analítica, não certificada pela quadratura. O diagnóstico com crivo de Eratóstenes até 10^6 calcula o subprincipal de três cardinalidades com G substituído por V; para Y=10^6,z=3, parcelas 0.7233496954, 0.4772329972, 0.0057874677, soma 1.2063701603. Para Y=10^6,z=10, soma 1.0473798856. Esses valores FINITOS não atingem 2; não há confirmação numérica do limiar assintótico. A coluna all2_includes_diagonal é diagnóstico bruto que inclui pares iguais e não entra na cota. Não é uma medição de E_Q ou J.

Fonte primária conferida visualmente: J. B. Rosser e L. Schoenfeld, Approximate formulas for some functions of prime numbers (1962), p.68, eqs. (2.30) e (2.31), https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf. Bastam as versões mais fracas acima. Não se assume RH.

## 6. Decisão e limites

Não vale tentar fechar E_Q/H<2 simplesmente estendendo a 154 até q=Y pelo mesmo principal relaxado, nem aumentar o número de âncoras abaixo desse corte. O próximo teste útil é conservar restrições reais sobre a parte acima de Y (inclusive paridade e número mínimo de fatores para que omega(t)>=4), ou evitar o módulo antes de comparar configurações aritméticas. O termo de cardinalidade 0 adicional no principal, por exemplo, inclui residual rugoso sem impor que haja pelo menos dois fatores distintos. Uma nova estimativa deve reduzir o principal, não apenas o erro do crivo ou sua norma de Fourier. A obstrução NÃO é uma cota inferior para J, E_Q, nem para a soma assinada real. Não há ganho em R_Q, revisão independente, certificação Lean, limiar efetivo ou demonstração de Legendre/RH. Nenhum force, merge, PR upstream ou build remoto solicitado.
