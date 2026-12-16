# Etapa 171 — Testemunhas de meio cardinal com orçamento multiplicativo exato

15/12/2026 (Brasília). HEAD inicial 25aa96a1b449da96b843bab6b82dc5f77ed92dba (170), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base 34–35 cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (173 à frente, zero atrás). Lidas 34–35, 84–85 e 168–170. Amplia-se a faixa do resultado 170 por geometria do produto das testemunhas, sem elevar a ordem do teorema exponencial. Sem RH, sem alegação de prioridade científica.

## 1. Resultado

Use H=2n+1, W(t)=30v²(1-v)², v=(t-n²)/H, A(t) da etapa 35 e M_m(n,epsilon;Q) da etapa 170: soma W|A| sobre t livre de quadrados na janela aberta, com exatamente 2m primos distintos, todos >n^c, c=1/m-epsilon, coprimo a Q. Fixe inteiro m>=2, B=4(2^(2m)-1), sigma=1/(16mB). Agora, para

    0<epsilon<=1/[2m(2m+1)] FIXO,

vale a cota pontual

    limsup_(n->infty) sup_Q M_m/H
    <= [2/((2m-1)sigma(m-1)!)] *
       integral_{x_i>=c, sum_(i=1)^m x_i<=1}
                 dx_1 ... dx_m /(x_1 ... x_(m-1))
    <= 2 (m epsilon)^m /[(2m-1) sigma (m-1)! m! c^(m-1)].     (1)

Mantém-se O_m(epsilon^m) mas a faixa anterior era epsilon<=1/(64m³B). Para m=3, a faixa passa de 1/435456 a 1/42, ampliação por 10368. Não se afirma que a constante nessa nova borda seja pequena nem que a massa verdadeira tenha a ordem da cota. Perto de epsilon=0 o quociente do segundo majorante de (1) pelo majorante da etapa 170 tende a 2 m^(m-1)/(2m+1)^m (para m=3, 18/343). Comparação de majorantes, não de massas físicas.

## 2. O ganho combinatório e a geometria física

Para t livre de quadrados na janela, t não é quadrado. Entre os subconjuntos de m fatores, exatamente metade tem produto d p < sqrt(t), por pareamento complementar. Marque QUALQUER um dos m fatores como p; d é o produto dos outros m-1. Existem m binom(2m,m)/2 testemunhas distintas e dp<=n+1. Cada log p>=log p_min. Pela cota combinatória da etapa 84,

    |A(t)| <= 2 binom(2m-2,m-1) log p_min
             <= 2/(2m-1) sum_(testemunhas) log p.

A razão segue diretamente dos fatoriais. O custo de exigir dp<=n+1 é dobrar o coeficiente da 170; em troca, a soma dos expoentes de d e p não ultrapassa 1+o(1). As testemunhas físicas têm p e os fatores de d >n^c, v'=t/(dp) também rugoso acima de n^c. Relaxar cardinalidade e distinção de p frente a d, bem como filtro Q, só aumenta a soma não negativa. Preservamos dp<=n+1; não relaxamos essa condição ao retângulo da 170. O resultado é válido para Q arbitrário por positividade.

## 3. Discrepância com domínio dependente do divisor

Para subintervalo J=(Y1,Y2] da janela, h=|J|, l<=D², D=floor(n^sigma), fixe d produto não ordenado de m-1 primos distintos >n^c e ponha I_d=(n^c,(n+1)/d]. Ignore intervalos vazios. Defina

    C_l(d)=sum_(p in I_d) log p [floor(Y2/(d l p))-floor(Y1/(d l p))].

Agrupe d em faixas diádicas [Z,2Z), com expoentes v=log(2Z)/log n, u=log((n+1)/Z)/log n. Então u>=c, v>=0, s=u+v=1+O(1/log n) e u<=1+O(1/log n). Há O(log n) faixas. O intervalo de p depende de d, mas os limites analíticos são uniformes nos extremos: o particionamento diádico da soma em p e o último subintervalo são permitidos pelo Teorema 9 de Granville–Ramaré, Mathematika 43 (1996), 73–107, preprint p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (página visualmente conferida nesta rodada; DOI 10.1112/S0025579300011608). Com ordem r=2m e B acima, a cota é

    |sum_(y<j<=y') Lambda(j)e(x/j)| << y^(1-(r+3)/(2B)) x^(1/B) log^(11/4)(16y)

para y<=y'<=2y, y<=x^(3/5)/5. Aplique a x=jY/(dl), 1<=j<=K=floor(n^k), k=3sigma, Y extremo de J. Domínio assegurado por 5u+3v+6sigma<6 com folga fixa, pois s=1+O(1/log n), u<=1+O(1/log n), 6sigma<1. A potência de y é positiva. Remova potências próprias com erro n^(u/2+o(1)). Pela discrepância ponderada de Erdős–Turán e integração dos restos fracionários (mesmo argumento 168–170), uniformemente em d da faixa e J,

    C_l(d)=h/(dl) sum_(p in I_d) log p/p
      +O_m(n^o(1)[n^(u-k)
          + n^(u+(2-(r+3)u/2+k)/B) d^(-1/B) l^(-1/B)
          + n^(u/2)]).

O primeiro erro divide a massa total de log p por K; o segundo usa a soma j^(1/B)/j <<_B K^(1/B). A condição de domínio vale inclusive para j=1, l máximo e d máximo. A variação de I_d não introduz derivadas nem soma adicional: a desigualdade de discrepância é aplicada separadamente para cada d com o mesmo majorante de caixa. Não se assume independência de primos.

## 4. Crivo e orçamento uniforme

Use a diagonalização de Selberg demonstrada em 84: pesos xi_i de suporte i<=D, xi_1=1, |xi_i|<=1, sum xi_i xi_j/[i,j]=1/G(D), G(D)=log D+O(1). Como sigma<c, o quadrado vale 1 para o cofator rugoso físico e é não negativo para todos. A expansão usa l=[i,j]. Reutilize sum_[i,j<=D] [i,j]^(-1/B) <<_B D^(2-2/B), provada em 168. Na faixa de d, sum d^(-1/B) << n^(v(1-1/B)), usando todos os inteiros para majorar erros. Os expoentes agregados por faixa são

    e1=s-k+2sigma,
    e2=s+[2-s-(r+1)u/2+k]/B+(2-2/B)sigma,
    e3=s-u/2+2sigma.

A nova hipótese sobre epsilon dá (2m+1)c/2-1>=1/(4m)=4B sigma. Em e2 o coeficiente de s é positivo; s<=1+O(1/log n), u>=c. Logo

    e1<=1-sigma+o(1),
    e2<=1-2sigma+sigma/B+o(1),
    e3<=1-c/2+2sigma+o(1)<1.

O domínio GR verificado acima e sigma<c valem para todo m>=2. As folgas de potência são fixas em m; o número logarítmico de faixas não as destrói. Não foi preciso impor m u<=1+sigma/2 como em 170. A tentativa de somente aumentar epsilon no retângulo daquela etapa falha porque o erro e1 cresce com m u; preservar o produto muda efetivamente o domínio. A cota de crivo agregada, incluindo o coeficiente de testemunhas, é

    2h/[(2m-1)G(D)] sum_d (1/d) sum_(p in I_d) log p/p + o(H).

Todos os erros são uniformes em J e Q; nenhum limite é uniforme em m crescente.

## 5. Termo principal sem perder o simplex

Integre os superníveis intervalares de W (integral dos comprimentos H, altura finita). O erro continua o(H). Pela medida de Mertens, em [c,1+o(1)], sum_p 1/p delta_(log p/log n) converge para dx/x; sum_p (log p)/(p log n) delta converge para dx. Isto segue pelas diferenças de somas de Mertens e Mertens ponderado nos intervalos fixos. Produtos de medidas convergem; o simplex sum x_i<=1 tem fronteira de medida zero e log(n+1)/log n=1+o(1). Descartar distinção de p em relação aos fatores de d só aumenta o principal. Ordenar os m-1 fatores distintos de d custa exatamente (m-1)!; permitir também suas repetições na soma ordenada só aumenta. Portanto o principal dividido por H tem limsup limitado pela primeira cota de (1), pois G(D)~sigma log n. Substitua x_i=c+y_i; o simplex y_i>=0, sum y_i<=m epsilon tem volume (m epsilon)^m/m!, e o denominador >=c^(m-1). Isso prova a segunda cota. Para epsilon->0 depois de n->infty, a comparação com 170 segue de log(U/c)~(U-c)/c, U=1/m+2m epsilon. A ampliação é do domínio da majorante, não de uma região já demonstrada pequena para E_Q inteiro.

## 6. Testes efetivamente executados

O corpo run do arquivo half_product_budget_171.js foi executado duas vezes em V8, saídas idênticas:
{"budgets":34727,"synthetic":1000,"physical":400,"masks":1227200,"marks":804056}

Orçamentos em m=2,...,8, 41 valores racionais de epsilon (zero apenas como teste de orçamento), 11 de u entre c e 1, 11 de s entre u e 1; todas as desigualdades de expoentes foram verificadas com frações BigInt exatas. A malha usa s<=1, a folga O(1/log n) é tratada pela prova, não pelo experimento. Os 1000 vetores de pesos inteiros testam a multiplicidade e a cota de testemunhas mesmo com empates. Os 400 produtos de primos distintos (m=2,...,5; seleção determinística, possíveis repetições de produtos) verificam a multiplicidade, dp<=n+1 por raiz inteira exata e a desigualdade logarítmica via comparação de potências de inteiros, sem ponto flutuante. Não são amostras assintóticas de rugosidade e não certificam GR, Mertens, o crivo assintótico ou Lean.

## 7. Saldo e decisão

Ganho substantivo: o mesmo teorema recíproco e mesmo nível fixo de crivo agora dão O_m(epsilon^m) numa faixa explicitamente maior, com coeficiente local melhor pela geometria do simplex. Decisão: explorar níveis dependentes da caixa e preservar restrições físicas antes de somar, mas só se produzirem economia relevante no orçamento global; a cota absoluta pode ser grande longe da fronteira. A demonstração reutiliza as entradas das etapas 84 e 168–170; é incondicional quanto a RH, sem revisão independente. Não houve melhoria de R_Q, cota global E_Q/H<2, limiar efetivo ou certificação Lean. Legendre e RH permanecem abertas. Nenhum force, merge, PR upstream, build remoto solicitado ou gasto externo.
