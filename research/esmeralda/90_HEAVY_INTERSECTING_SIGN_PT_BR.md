# Etapa 90 — Família intersectante pesada e constante unilateral ótima

12/12/2026. HEAD inicial 7889bd26a97622093fd3e078fd193ffb140c9a20, main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,38,67,85,88,89. Refinamos a etapa 89 usando o fato de que os representantes pesados das cadeias não podem ser disjuntos. Resultado incondicional quanto a RH, independente de 65/77; o corolário aritmético reutiliza o crivo 84/85. Não é solução de Legendre/RH.

## 1. Cota unilateral ponderada

Seja t livre de quadrados, 2m primos distintos ordenados p_i, m>=3. Também trabalhamos com pesos positivos ordenados a_i, inclusive empates. Defina T=sum a_i, a=a_1,b=a_2,L=T-a-b,N=2m-2,k=m-2, sigma=(-1)^(m-1), A=sum_S (-1)^|S| (T-2sum_S a_i)_+, O=(-sigma A)_+. No conjunto V dos N índices restantes, seja

    F={U subset V: |U|=k, 2(a+b+sum_U a_i)>T},
    c(U)=min(2a, [2(a+b+sum_U a_i)-T]_+).

Proposição:

    O <= 2 sum_{U in F} c(U)
      <= 4 a binom(2m-3,m-3).                                 (1)

De fato, F é intersectante. Dois U,U' disjuntos deixam exatamente dois índices em V; seus pesos somam >=2b>=a+b. Logo sum_U a_i+sum_U' a_i<=T-2(a+b), enquanto ser membro de F exigiria soma estritamente maior. EKR (N=2m-2>=2k, k>=1) dá |F|<=binom(N-1,k-1).

Resta provar a primeira desigualdade, não simplesmente contar todos os termos do reticulado. Agrupar os dois menores pesos, como em 89, dá A=sum_{S subset V} (-1)^|S| tau(L-2sum_S a_i), tau(x)=max(0,min(2a,a+b-|x|)). Decomponha em cadeias simétricas saturadas (de Bruijn–Tengbergen–Kruyswijk). O suporte aberto tem largura 2(a+b)<=4b e os passos são >=2b, portanto no máximo dois termos consecutivos não nulos por cadeia. No máximo um deles tem sinal -sigma. Uma cadeia com contribuição oposta positiva tem um termo desse sinal, de índice S e magnitude tau>0; sua própria contribuição oposta é <=tau. Necessariamente |S| != m-1.

Se |S|<=k, escolha o representante U de nível k na própria cadeia: ele existe por simetria e saturação e contém S. Vale tau(L-2sum_S a_i)<= [2(a+b+sum_S a_i)-T]_+ e <=2a. Assim U in F e tau<=c(U). Se |S|>=m, escolha o complemento do representante de nível m na mesma cadeia. Ele contém V\S, tem nível k e, pela paridade de N e pela simetria de tau, fornece a mesma desigualdade. Os representantes inferiores são distintos entre cadeias; os complementos dos superiores também. Assim cada U recebe no máximo dois termos, um de cada tipo. Subaditividade da parte positiva demonstra (1). As cadeias unitárias não entram. Esse argumento também preserva a amplitude de cada representante, em vez de usar apenas o maior produto da etapa 89.

## 2. Otimalidade da constante

Para a família de 2m pesos (a,...,a,3a), com 2m-1 pesos iguais a a, L=2ma e tau só é positiva quando sum_S a_i=ma (todos os pesos são múltiplos de a). Se S contém o último peso 3a, deve conter m-3 dos 2m-3 pesos menores de V, portanto |S|=m-2. Se não contém, deve ter m pesos menores, sendo o complemento do primeiro tipo. Todos os termos não nulos têm sinal -sigma e magnitude 2a. Logo

    O=4 a binom(2m-3,m-3).

A constante é exata no modelo de pesos. Para primos distintos, escolha 2m-1 primos em [Y,2Y] e o último em [Y³,2Y³], possíveis pelo teorema dos números primos para Y grande e m fixo. Os pesos divididos por log Y tendem à configuração acima. Por continuidade e homogeneidade do coeficiente A, O/log p_1 tende a 4 binom(2m-3,m-3). Portanto a constante também é ótima como supremo na classe de inteiros livres de quadrados de 2m fatores primos distintos. Não significa que a configuração saturante ocupe massa principal em uma janela curta.

A razão nova/antiga da constante da etapa 89 é (m-2)/(m-1). m=3 recupera 4 log p_1 da etapa 86. m=4 dá O=A^+<=20 log p_1 (antes 30), com igualdade no modelo de pesos, e m=5 dá O=A^-<=84 log p_1 (antes 112). Não se pode melhorar a constante universal apenas substituindo log p_1 por um coeficiente menor sem acrescentar informação geométrica ou aritmética.

## 3. Cota pontual de massa

Conserve X=n²,H=2n+1,B=(n+1)²,W=30v²(1-v)², v=(t-X)/H no intervalo, zero fora. O_{2m}(n,z;Q) é a massa W O de t livre de quadrados com 2m fatores, P^-(t)>z e (t,Q)=1. Escreva p=p_1. Pela segunda aplicação de EKR (etapa 85), há pelo menos B_m=binom(2m-2,m-2) divisores d=p prod U com |U|=m-2 dentre os 2m-1 outros fatores, dp<=sqrt(t)<n+1. A razão entre 4 binom(2m-3,m-3) e B_m é 2(m-2)/(m-1). Portanto

    O(t)<= [2(m-2)/(m-1)] log p * #bons.

Conte por todos esses divisores, descarte condições no cofator apenas em soma não negativa, e use o crivo adaptativo 84/85 com D=floor(p^alpha), 0<alpha<1/2, G(D)=log D+O(1):

    sum_{v:P^-(v)>p} W(dv)<= H/[d G(D)]+O(p^(2alpha)).

Como antes, para P<=p<2P, cada d<= (n+1)/P determina p e m, e o custo de erro agregado é O_alpha(H P^(2alpha-1) log(2P)). O coeficiente 2(m-2)/(m-1)<=2 é uniforme. Defina S_m(n,z) como soma de 1/d sobre d livres de quadrados com m-1 primos, p=P^-(d)>z, dp<=n+1. Para qualquer coleção I de setores m>=3, mesmo variável,

    sum_{m in I} O_{2m}/H
      <= [1/alpha+O_alpha(1/log z)] sum_{m in I} [2(m-2)/(m-1)] S_m(n,z)
         + O_alpha(z^(2alpha-1) log(2z)).                       (2)

O no primeiro fator pode ser tomado positivo. Uniforme em n,z>=2,Q,I. Para rho>0 fixo, z=n^rho, convergência de medidas por soma parcial da eq.1.4 de Selberg e argumento geométrico 85 dão S_m -> J_m(rho), onde J_m é a integral da etapa 85. Depois de n->infinito, alpha sobe a 1/2:

    limsup sup_Q O_{2m}(n,n^rho;Q)/H <= [4(m-2)/(m-1)] J_m(rho).  (3)

Em oito fatores o sinal oposto é POSITIVO, e a constante cai de 16/3 (85, absoluta) para 4 (89, unilateral) e agora 8/3: redução de 50% frente à 85, ou 33,3% frente à 89, para todo rho fixo>0. Para m=5 o sinal oposto é negativo, constante 3. Não é melhoria de 50% de E_Q total; para alta rugosidade, as cotas 87/88 podem ser melhores. A restrição ponderada (1) não é conservada integralmente na soma de cofatores (2). A decisão foi esgotar a melhoria universal do coeficiente primeiro; a otimalidade acima limita esta rota. Sem transportar o peso F para estimativas de cofatores, não há ganho adicional por diminuir apenas a constante universal.

## 4. Fontes e testes

Fontes primárias reabertas e conferidas visualmente nesta rodada: Erdős, Ko e Rado, Intersection theorems for systems of finite sets (1961), Teorema 1, p.313, https://www.renyi.hu/~p_erdos/1961-07.pdf ; de Bruijn, van Ebbenhorst Tengbergen e Kruyswijk, On the set of divisors of a number (1951), Teorema 2, p.192, https://pure.tue.nl/ws/portalfiles/portal/4373475/597494.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), eqs.1.1,1.4, p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A forma de crivo usada é a derivação da etapa 84; não se atribuem as novas deduções a esses artigos.

Executado o corpo run de heavy_intersecting_sign_test.js em V8 nesta rodada antes de publicar a mesma representação textual. Saída:
{
  "integerVectors": 8286,
  "directTerms": 5287104,
  "intersections": 3903833,
  "chainChecks": 351224,
  "injections": 41770,
  "sharpVectors": 24,
  "strictVersus89": 3194,
  "physicalVectors": 252,
  "physicalTerms": 342720,
  "physicalIntersections": 12297,
  "physicalWitnesses": 27183,
  "primeExamples": [
    {
      "m": 3,
      "p0": 101,
      "ratio": 0.9294693518385544
    },
    {
      "m": 3,
      "p0": 307,
      "ratio": 0.9514539068175153
    },
    {
      "m": 3,
      "p0": 1009,
      "ratio": 0.9854021465145945
    },
    {
      "m": 4,
      "p0": 101,
      "ratio": 0.9043150019437888
    },
    {
      "m": 4,
      "p0": 307,
      "ratio": 0.9507318821626304
    },
    {
      "m": 4,
      "p0": 1009,
      "ratio": 0.9869407060604721
    },
    {
      "m": 5,
      "p0": 101,
      "ratio": 0.886048113247831
    },
    {
      "m": 5,
      "p0": 307,
      "ratio": 0.9470504611510594
    },
    {
      "m": 5,
      "p0": 1009,
      "ratio": 0.9861203129624849
    },
    {
      "m": 6,
      "p0": 101,
      "ratio": 0.8658250553503398
    },
    {
      "m": 6,
      "p0": 307,
      "ratio": 0.9417888409446339
    },
    {
      "m": 6,
      "p0": 1009,
      "ratio": 0.9847472498357153
    }
  ]
}

Os testes cobrem enumeração de pesos ordenados, amostras determinísticas, a família extremal para m=3..8, cálculo direto de A, cadeia por cadeia, injeção de multiplicidade <=2, interseções e a cota ponderada. As configurações físicas usam primos distintos verificados por divisão de teste, produtos e razões exatas BigInt para o sinal, a cota ponderada e testemunhas de crivo. Somente as razões ilustrativas primeExamples são calculadas com logs flutuantes. Não houve execução Node separada, teste de assíntota de distribuição de primos em janelas ou certificação Lean.

## 5. Limites

Resultado incondicional de geometria de divisores e corolário de massa usando crivo 84/85. Falta controlar as parcelas de sinal predominante positivo (semiprimos, seis, dez etc.) e combinar com cancelamento em baixa rugosidade para E_Q/H<2 com margem fixa. Não houve melhoria dos quadrados próprios, revisão independente, limiar efetivo ou verificação de prioridade científica. Legendre e RH continuam em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
