# Etapa 181 — Corte de frequências sensível aos módulos do crivo

16/12/2026. HEAD inicial 491ec366e0ef9d30e5fe8fe02f16b2c46bc8af73 (180), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (183 à frente, zero atrás). Relidas 34,35,93,179,180; guia 0.0.7 consultado. Sem reivindicação de prioridade.

## 1. Resultado

Notação de 179–180: H=2n+1, N=n+1, W(t)=30z²(1-z)², z=(t-n²)/H na janela aberta. A(t)=sum_{h|t} lambda(h)(log t-2log h)_+. C é um conjunto arbitrário de produtos D=p1 p2 p3 p4 de primos distintos ordenados; M_C^+ soma W(t)A(t)_+ sobre t=D p q com p4<p<q primos, D em C, (t,Q)=1. Escreva a,b,c,d para os logs de p1,p2,p3,p4, u=2(a+b-c)_+, v=2(a+b-d)_+, e O(u,v) para a sobreposição da 179. Mantemos B=floor(n^(1/20)) e a mesma diagonal G2(B) da 93.

Para D<=n^(3/8), obtemos

    M_C^+/H <= (1/G2(B)) sum_{D in C} (4ab-O(u,v))/D
                  + O(n^(-1/60) log^6(2n)).                (1)

A estimativa é pontual e uniforme em C e Q, sem RH, sob as entradas anteriores de perfil e crivo. O domínio da 180 era D<=n^(1/3) com resto n^(-1/90) log^6 n; na faixa original esta revisão dá n^(-2/45) log^6 n. O nível e o termo principal não mudam. A economia é analítica, não uma afirmação de redução da massa observada.

## 2. Discrepância com módulos

A 180 demonstra a fase f(j)=kY/(D l1 l2 j) para j~P/l1, n/(2D)<=P<=N/sqrt D, Y~n². Os módulos l1,l2<=B². A derivada segunda tem módulo comparável a kY l1²/(D l2 P³), com razão absoluta. O teste da segunda derivada dá

    |sum_j e(f(j))| << sqrt(k n²/(D l2 P)) + sqrt(D l2 P³/(k n² l1²)).

Em vez de contar P termos na discrepância, contamos O(P/l1) (P/l1 cresce uniformemente). Escolha

    K=floor(P (D l2/(l1² n²))^(1/3)).

Para D<=n^alpha e B<=n^beta, K antes do piso é >> n^((1-2alpha-4beta)/3). Assim K>=1 para n grande se alpha+2beta<1/2. Na escolha alpha=3/8, beta=1/20, essa potência é 1/60; também P/l1>>n^(1-alpha-2beta). O piso perde no máximo fator 2.

Erdős–Turán e a soma em k de k^(-1/2) e k^(-3/2) dão discrepância absoluta

    << P/(l1 K) + sqrt(K n²/(D l2 P)) + sqrt(D l2 P³/(n² l1²))
    << n^(2/3) D^(-1/3) (l1 l2)^(-1/3)
         + n^(1/2) D^(-1/4) sqrt(l2)/l1.                   (2)

A última parcela usa P<=N/sqrt D. O primeiro termo preserva os dois módulos, que a 180 descartava. Integrar superníveis de partes fracionárias e subtrair extremos Y1,Y2 cancela as meias unidades. O erro harmônico O(1) é absorvido pelo primeiro termo (l1 l2<=B^4 e alpha<=3/8). Somando blocos, para I dentro de (n/D,N/sqrt D), J=(Y1,Y2] na janela, h=|J|, a contagem de pares de inteiros x,y com x em I, Dxy em J, l1|x,l2|y é

    h/(D l1 l2) integral_I dx/x + O(log(2n) vezes (2)).

## 3. Soma ponderada dos erros de Selberg

Para e=[i,j] livre de quadrados, expandir 1_{e|xy} em 3^omega(e) termos com l1,l2|e, l1*l2>=e. Logo a primeira parcela do erro é majorada por n^(2/3) D^(-1/3) e^(-1/3) por termo. A segunda é majorada por n^(1/2) D^(-1/4) B. Mantemos os pesos de módulo <=1, i,j<=B, da 93.

A economia decorre da soma

    sum_{i,j<=B} 3^omega([i,j]) [i,j]^(-1/3)
           << B^(4/3) log^4(2B).                           (3)

Prova: escreva i=g a, j=g b, gcd(a,b)=1, [i,j]=gab. Retire a restrição coprima numa soma positiva; 3^omega(gab)<=3^omega(g)3^omega(a)3^omega(b). Como 3^omega(m)<=tau_3(m), sum_{m<=T}3^omega(m)<<T log²(2T) por contar triplas de produto <=T. Soma parcial fornece sum_{m<=T}3^omega(m)m^(-1/3)<<T^(2/3)log²(2T). Portanto o lado esquerdo de (3) é

    << B^(4/3) log^4(2B) sum_{g>=1}3^omega(g) g^(-5/3),

e a série converge por comparação com zeta(5/3)^3. Para a segunda parcela, a soma sem [i,j]^(-1/3) é O(B² log^4(2B)), como na 93.

A densidade g(e)=prod_{s|e}(2/s-1/s²), a forma quadrática e a diagonal não são modificadas. Primos p,q>B no domínio, pois p>n/D e y>n²/(N sqrt D) mesmo relaxando q>p. A nova contagem superior é

    h/(D G2(B)) integral_I dp/p
      + O(log^5(2n) [B^(4/3) n^(2/3) D^(-1/3)
                      + B³ n^(1/2) D^(-1/4)]).

A transferência por superníveis da 180 preserva o termo principal: a área positiva de K(g) da 179 é 8ab-2O(u,v), |dp/p|=dg/2; o congelamento de g na janela tem erro agregado O(1/n) normalizado, e a pequena banda g*=0 também O(1/n), conforme 180. Multiplicar os restos por O(log n), somar todos os inteiros D<=n^alpha, dividir por H dá

    << log^6(2n) [n^(-1/3+4beta/3+2alpha/3)
                   + n^(-1/2+3beta+3alpha/4)].

Em alpha=3/8, beta=1/20, os expoentes são -1/60 e -11/160. Em alpha=1/3 são -2/45 e -1/10. O método admite qualquer alpha<2/5 fixo no mesmo nível beta=1/20; no endpoint 2/5 o primeiro expoente é zero e o corte mínimo deixa de crescer. A 180, com o mesmo nível, exigia alpha<7/20. Não reivindicamos otimalidade. Escolhemos 3/8 por margem explícita. Isso prova (1).

## 4. Fontes, testes e limites

Conferidos visualmente nesta rodada: Erdős–Turán, On a problem in the theory of uniform distribution I (1948), p.374, Teorema III, https://users.renyi.hu/~p_erdos/1948-02.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf . Relida a derivação de Selberg/G2 na 93; não se reivindica auditoria independente da cadeia anterior.

Corpo run de modulus_sensitive_discrepancy_181.js executado duas vezes em V8, resultados coincidentes:
{"budgets":25651,"cuts":1102,"assignments":1915,"inclusion":224175,"gcdChecks":62500}

25651 verificações de orçamentos racionais em unidades 1/600 (incluindo repetições por alpha); 1102 cortes com K>=1 e balanço exato de cubos BigInt (configurações deliberadamente mais amplas que o domínio assintótico; casos K=0 não usados); 1915 atribuições de fatores de crivo e 224175 comparações da inclusão-exclusão com a condição e|xy; 62500 decomposições por MDC. Inteiros pequenos nos testes de divisibilidade, BigInt nos cortes. Não são testes da distribuição de primos nem prova do erro assintótico.

Decisão: preservar os módulos antes de agregar os erros, evitando reduzir o nível de crivo. O cancelamento geométrico assinado ainda não transportado a primos, D>=n^(2/5) não coberto por esta técnica com beta fixo, nenhum ganho novo em R_Q ou na cota global E_Q/H<2. Não há limiar efetivo, Lean, revisão independente nem novidade científica estabelecida. Legendre e RH em aberto. Sem force, merge, PR upstream, build remoto oneroso solicitado ou despesa externa.
