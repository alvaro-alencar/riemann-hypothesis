# Etapa 39 — Kátai esparso: energia conjunta dos modos e ampliação da faixa equilibrada

10/12/2026. Continuação de d6e79f57eb91396405903011788b018ee539767d, com as Etapas 36–38 incorporadas. Demonstração em texto, incondicional, reutilizando a geometria da Etapa 36. Não é prova de Legendre ou RH; não se estabeleceu originalidade científica. A melhora é quantitativa na faixa eliminável, mas não atinge uma faixa de razão polinomial em n.

## 1. Enunciado

Fixe Q, inteiro positivo, e o kernel w(v)=30v²(1-v)² em [0,1], zero fora. Ponha X=n², H=2n+1, b=(n+1)², W_n(l)=w((l-X)/H), L=log log n. Para qualquer parâmetro real 3<=B<=L, que pode depender de n, ponha D=floor(n/B), M=floor(X/D). As somas da Etapa 36 são

    A_bal=sum_{D<d<=n,(dm,Q)=1} lambda(d) W_n(dm) log(m/d),
    B_bal=sum_{D<d<=n,(dm,Q)=1} lambda(m) W_n(dm) log(m/d).

**Proposição incondicional.** Uniformemente em B nessa faixa, para n suficientemente grande,

    |A_bal|+|B_bal| <<_{Q,w} H (1+log B) sqrt(B/L).

Em particular, B=L^(3/4) dá erro O(H (1+log L)L^(-1/8)). A escolha mais ampla B=L/(log L)^4 dá erro O(H/log L). Esta última escolha satisfaz B>=3 somente assintoticamente, em escalas enormes. Mais geralmente, B=L/(log L)^(2+epsilon), epsilon>0 fixo, dá o(H). A Etapa 36 atingia B=L^(1/4). O método não elimina o setor d<=n/B, não fornece uma cota inferior de primos e não demonstra a desigualdade residual.

## 2. Geometria esparsa e preparação da expansão

Use a complementação exata da Etapa 36: X<dm<b, D<d<=n equivale a X<dm<b, n<m<=M, pois HD<=X para B>=3 e n grande. Logo ambas as somas têm a forma de somas exteriores em r, sobre (D,n] ou (n,M], de lambda_Q(r)=lambda(r)1_{(r,Q)=1}, com a variável interna livre salvo coprimalidade, e peso +/- log(l/r²). Note M<=2nB. Para r em [R,2R] com R>=n, e fixo e|Q, o número de pares (r,j) com X<re j<b é O_Q(n): fixando j, há O(H/(ej)+1) r, e j pertence a [X/(2eR), b/(eR)], uma faixa de razão limitada, com O(n²/R+1) inteiros. Como R>=n e R<=2nB, a cota segue da soma harmônica. Cada r admite O_Q(1) j. Portanto a energia bruta do somatório interno no bloco é O_Q(n (1+log(R/n))²), e não O(R (1+log(R/n))²). Isso motiva tratar os modos conjuntamente.

Inclusão-exclusão na variável interna, para cada e|Q, e Poisson como na Etapa 36 escrevem a soma exterior como

    sum_{r in I} lambda_Q(r) sum_{h in Z} a_h(r) exp(-2 pi i h X/(e r)),
    a_h(r)=(H/(er)) ghat_r(hH/(er)),
    g_r(v)=+/- w(v) log((X+Hv)/r²),

com I subintervalo de um bloco [R,2R], n/(2B)<=R<=2nB. A transformada usa exp(-2 pi i tv). Os sinais e coeficientes mu(e) são os da Etapa 36. Para L_R=1+|log(R/n)|, as estimativas ali demonstradas (três integrações por partes, com os termos de fronteira de ordem três) dão

    sup |a_h| + var(a_h) <<_{Q,w} (n/R)L_R(1+|h|n/R)^(-2).

Variação total é no bloco, inclusive em subintervalos; extensões por zero custam no máximo duas vezes o supremo. Derivar a transformada em sua variável t custa no máximo uma potência do decaimento na derivada em r, como na Etapa 36. Consequentemente, para

    V_R = L_R² min((R/n)², n/R),

temos a cota de energia

    sum_{h != 0} sup |a_h|² <<_{Q,w} V_R.

Se a=R/n<=1, use sum_{h>=1}(1+h/a)^(-4)<=a^4 sum h^-4; se a>=1, use sum_{h>=1}(1+h/a)^(-4)<=a/3 por integração. Essa economia é o ponto novo em relação à soma dos módulos de cada modo. A prova abaixo transfere a economia também para as correlações nas dilatações de Kátai.

## 3. Truncamento e eliminação das ressonâncias

Escolha K=floor(L^4), P=floor(n^(1/16)), e o conjunto de primos K<p<=P, com S=sum 1/p~L por Mertens. O corte inferior K é essencial: para p,q distintos nesse conjunto e 0<|h|,|k|<=K, a igualdade hq=kp é impossível, pois p dividiria h. Ponha

    a(r)=1_I(r) sum_{0<|h|<=K} a_h(r) exp(-2 pi i h X/(e r)).

A função a depende do bloco e de n, e já está sem o modo zero. Para p,q no conjunto, o suporte comum de a(pm) e a(qm) exige p/q entre 1/2 e 2; de outro modo a correlação é zero. Também trataremos p=q=1 para a energia não dilatada. Ao expandir a correlação em h,k, a fase é

    -X(h/p-k/q)/(e m).

Se hq-kp!=0, no suporte m~R/p a segunda derivada em módulo é comparável, com constantes de Q fixo, a n² |hq-kp| p/R³. O teste de segunda derivada de van der Corput (Graham e Kolesnik, Theorem 2.2, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf , p.8; enunciado textual recuperado nesta rodada) dá em qualquer subintervalo

    <<_Q n sqrt(|hq-kp|/(pR)) + R^(3/2)/(n sqrt(|hq-kp|p))
    <<_Q sqrt(n)(sqrt(K B)+B^(3/2)).

Usamos 1<=|hq-kp|<=C K p e n/(2B)<=R<=2nB. Isso vale inclusive para p=q=1 com h!=k. Pela soma parcial, os pesos a_h(pm) conj(a_k(qm)) custam no máximo O((n/R)² L_R²) em supremo e variação total. Multiplicar por O(K²) pares de modos ainda dá erro O(n^(1/2+o(1))), uniformemente em todos os parâmetros B<=L e p,q admissíveis, com Q fixo. Aqui n^o(1) denota fatores limitados por potências fixas de L e 1+log L; não contém potências de P. Nenhuma ortogonalidade de Liouville foi pressuposta.

Se p=q, os modos h=k não oscilam e o seu total é limitado por O((R/p+1)V_R), pelo limite de energia da seção 2. Como R/p tende uniformemente a infinito para p<=P, segue

    sum_m |a(pm)|² << (R/p) V_R + O(n^(1/2+o(1))),
    sum_r |a(r)|² << R V_R + O(n^(1/2+o(1))),
    |sum_m a(pm) conj(a(qm))| << n^(1/2+o(1)), p!=q.

Os suportes I não precisam ter o comprimento integral do bloco; todas as cotas são superiores uniformes. O erro é absorvível pois R V_R >> n/L³ em toda a faixa. Essa prova mantém o termo diagonal com a energia quadrática dos modos, não com a soma de suas magnitudes.

## 4. Kátai com energia esparsa

A ferramenta é o argumento clássico de dilatações primas de Kátai, reproduzido aqui com os pesos a e o conjunto de primos dependente de n. Referência: Bergelson, Kułaga-Przymus, Lemańczyk e Richter, A generalization of Kátai's orthogonality criterion with applications, DCDS 2019, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108 (enunciado consultado). Não atribuímos a presente faixa quantitativa a esse artigo.

Escreva omega_P(r)=sum_{K<p<=P}1_{p|r}. A contagem de múltiplos, expandindo o quadrado da diferença, dá

    sum_{r<=2R}(omega_P(r)-S)² <= 2R S + O(P²+PS) << R S.

A última passagem usa R>>n/L, P²<=n^1/8 e S~L. Para qualquer f completamente multiplicativa, |f|<=1, temos, por Cauchy-Schwarz e pela identidade exata de multiplicatividade,

    S sum_r f(r)a(r)
      =sum_m f(m) sum_{K<p<=P} f(p) a(pm) + O(R sqrt(S V_R)).

Com efeito o erro é <=sqrt(R S)*sqrt(R V_R) pela energia não dilatada da seção 3. Na soma principal aplique Cauchy-Schwarz em m<=2R, depois expanda o quadrado. A diagonal custa O(R S V_R+P n^(1/2+o(1))); a soma fora da diagonal custa O(P² n^(1/2+o(1)))=O(n^(5/8+o(1))). Como R S V_R>> n/L³, todos esses erros são absorvidos. Portanto o módulo da soma principal é também O(R sqrt(S V_R)). Dividindo por S:

    |sum_r f(r)a(r)| << R sqrt(V_R/L).

A prova aplica-se a lambda_Q, que é completamente multiplicativa de módulo <=1, e não se usa hipótese de Riemann. A escolha de P e K assegura simultaneamente não ressonância e uma soma de recíprocos S~log log n. Não se está aplicando uma versão assintótica de Kátai para uma sequência fixa a uma família triangular sem uniformidade; a demonstração direta controla todos os erros relevantes.

## 5. Soma dos blocos e caudas

Nos blocos R<=n, a nova cota é O(R² L_R/(n sqrt L)); somando geometricamente obtém-se O(n/sqrt L). Nos blocos R>=n é O(sqrt(nR) L_R/sqrt L); a soma geométrica até 2nB é O(n (1+log B) sqrt(B/L)). O possível bloco que cruza n pode ser dividido em dois, sem mudança de ordem.

A cauda |h|>K é limitada em módulo pela estimativa de duas integrações por partes da Etapa 36: por r custa O_Q((r/n)(1+|log(r/n)|)/K). Somada até 2nB, custa O_Q(n B²(1+log B)/L^4). Como 3<=B<=L, esta parcela é absorvida pela cota da seção 1. O modo zero é uma soma de lambda_Q(r)/r multiplicada por +/-rho_Q(J_n-2H log r), J_n=integral W_n(l)log l dl. Pelo PNT com erro clássico de Mertens para lambda_Q, deduzido na Etapa 34, suas caudas a partir de n/(2B) são menores que toda potência inversa de log n. Isso dá O_{Q,A}(H(log n)^(-A)) para cada A fixo, uniformemente B<=L; o fator log n de J_n pode ser absorvido usando A+1. A soma dos finitíssimos e|Q não muda a ordem. A proposição fica demonstrada.

## 6. Consequência para o resíduo

Com B=L/(log L)^4 e D=floor(n/B), temos A_bal=B_bal=O_Q(H/log L), logo as duas projeções de paridade também se anulam nessa escala. Para o corte curto,

    A_short=2 C_Q H+o(H),
    B_short=sum_{d<=D,(dm,Q)=1} lambda(m)W_n(dm)log(m/d),
    S_Q+R_Q=(A_short-B_short)/2+o(H).

As notações são as das Etapas 35–36, C_Q=zeta(2) prod_{p|Q}(1-p^-2). A barreira da lacuna permanece B_short/H>=8-6C_Q-o(1). Para Q=210 é 1.812362303-o(1). O novo corte reduz a região restante por um fator assintoticamente maior, mas não altera a constante da margem. A parte restante inclui d=1, em que o comprimento da soma de Liouville é de ordem sqrt(X), e d próximos de D, com comprimento interno apenas da ordem B. Nenhuma cota pontual adequada foi obtida para essa soma assinada completa.

A escolha de Q continua fixa. Não tomamos Q crescendo com n. Também não afirmamos que a economia da seção 4 permita B=n^c: o fator sqrt(B/L) cresceria sem limite, além de invalidar a uniformidade das correlações e da cauda. Uma extensão substantiva precisaria obter mais que a economia de Kátai de ordem sqrt(log log n), ou controlar o resíduo longo por outra estrutura. O resultado não elimina o obstáculo de paridade de Selberg.

## 7. Execução real dos testes

Arquivo sparse_katai_test.py, Python com NumPy. Comandos executados no ambiente local:

    python sparse_katai_test.py --test
    python sparse_katai_test.py
    git hash-object sparse_katai_test.py

5/5 testes passaram em 0,027 s. Foram verificadas as ressonâncias hq=kp, a cota racional da soma de energia dos modos, a identidade ponderada de Kátai e Cauchy-Schwarz com frações exatas, a contagem esparsa dos produtos por duas ordens de soma, e o orçamento de expoentes. A última comparação de logaritmos do teste de expoentes usa ponto flutuante apenas como diagnóstico. Hash Git local efetivamente calculado: dfce90b9164dc1c4e444dbbd4db1d56ef1affbf8.

O experimento abaixo calcula o somatório interno para e=1, com peso log(r/j) e W_n, e subtrai seu modo zero (integral numérica de Gauss-Legendre com 32 nós). Não há coeficientes de Liouville no diagnóstico de energia; ele testa a geometria e a escala, não a estimativa assinada nem a assíntota. A contagem do suporte usa inteiros exatos, os pesos são flutuantes. R/n=1,2,4,8,16 são valores ilustrativos, fora do regime dos parâmetros assintóticos K e P para os tamanhos calculados.

| n | R/n | cofatores no suporte | energia bruta/(n L_R²) | energia centrada/(n L_R²) | energia centrada/(R L_R²) |
|---:|---:|---:|---:|---:|---:|
|16384|1|16384|1.29235068|0.22649489|0.22649489|
|16384|2|22701|3.09731195|1.64786074|0.82393037|
|16384|4|22731|4.23167614|3.21148005|0.80287001|
|16384|8|22701|4.94702068|4.34275049|0.54284381|
|16384|16|22680|5.43135462|5.09713251|0.31857078|

Foram executadas 15 configurações (n=1024,4096,16384, cinco razões R/n). A tabela mostra a última sequência; os números completos saem no script. Não foi realizado crivo até um grande limite nem teste de zeros. A prova assintótica depende das ferramentas analíticas explicitadas acima, não da extrapolação destes dados. Sem formalização Lean, revisão independente ou validação de prioridade. Legendre permanece em aberto.

Main preservada, nenhuma alteração na prova upstream, sem PR, merge, build remoto ou gasto externo iniciado.
