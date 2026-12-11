# Etapa 50 — Fronteira de sinal do maior primo e massa quadrática do canto de dois fatores grandes

11/12/2026. Base a92979cf68dbda9f7a0485c8b0bb8c84766af24e, Etapa 49; também lidas Etapas 48, 38, 36, 30, 21–23. Resultados incondicionais quanto a RH, demonstrações em texto sem revisão independente. Não se alega prioridade ou solução de Legendre/RH. Mudança deliberada do corte global de fatores para a geometria dos setores baixos.

## 1. Restrição ótima de sinal em função do menor e do maior peso

Para t livre de quadrados com r=2m>=4 fatores primos distintos, mantenha A(t)=sum_{d|t} lambda(d) (log t-2 log d)_+, x_+=max(x,0). Escreva a_i=log p_i em ordem crescente, L=sum a_i, a=a_1, b=a_r, s=L-b, Delta=s-b=L-2b. No modelo de pesos positivos a identidade exata é

    A=-2 sum_{S subset {1,...,r-1}} (-1)^|S| (Delta-2 sum_{i in S}a_i)_+.

Prova: pela complementação de todos os r índices, A=sum_{S subset restantes}(-1)^|S| |L-2 sum_S a_i|. A soma alternada da parte linear L-2 sum_S a_i é zero pois há pelo menos 2 índices restantes. Usando |x|=x+2(-x)_+ e complementando no conjunto de r-1 índices (ímpar), obtemos precisamente o sinal -2 acima. Logo A=0 se Delta<=0; se 0<Delta<=2a, A=-2Delta. Para 0<=Delta<=4a não há subconjuntos de dois ou mais índices com parte positiva não nula, portanto

    A=-2Delta+2 sum_{i<r}(Delta-2a_i)_+.

Em particular A<=0 se Delta<=2a(r-1)/(r-2), já que este limiar é <=4a e A<=2[(r-2)Delta-2(r-1)a] para 2a<=Delta<=4a. Concluímos a condição necessária ESTRITA

    A(t)>0 => P^+(t) [P^-(t)]^((r-1)/(r-2)) < sqrt(t),  r>=4.

Para r=4 já sabemos da Etapa 38 que A<=0 em toda parte; o resultado é útil para r>=6. O limiar em Delta/a é ótimo como garantia universal de sinal no modelo de pesos positivos para cada r par >=6: fixe r-1 pesos iguais a a, escolha o maior b=(r-1)a-Delta. Para Delta/a imediatamente acima do limiar, b>=a, Delta<4a e a fórmula linear dá A>0; abaixo dá A<0. A continuidade também permite aproximar esses pesos relativos por logaritmos de primos distintos em [T^u,2T^u], via PNT para cada u fixo positivo; não se alega ocorrência em toda janela.

Assim, para rugosidade n^c fixa, todo termo positivo com r>=6 tem o maior fator abaixo de n^(1-c(r-1)/(r-2))(1+O(1/n)). Para qualquer delta<c(r-1)/(r-2) fixo, os compostos desse setor com um primo >n^(1-delta) são não positivos para n grande. O critério envolve o menor primo REAL de cada inteiro, não apenas o corte c. Não se excluem semiprimos pelo critério.

Há também identidade complementar útil no canto de dois fatores grandes: se os dois maiores pesos são b>=q e s0=sum dos restantes<=b+q, ponha g=b-q. Agrupando os dois maiores como na fórmula trapezoidal da Etapa 49, e usando a soma alternada da constante 2q=0 nos restantes, resulta

    A=-sum_{S subset restantes}(-1)^|S| (|s0-2 sum_S a_i|-g)_+.

Esta identidade confirma que não há sinal universal nesse canto. O resultado quantitativo seguinte não depende de supor seu sinal.

## 2. Uma cota pontual para o canto de dois primos grandes

Conserve X=n², H=2n+1, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Para 0<delta<=1/100 fixo, c>0 fixo, r=2m>=4 fixo, defina J_r(n,c,delta) como a soma de W(t)|A(t)| sobre t livre de quadrados com r fatores, P^-(t)>n^c e pelo menos dois fatores >n^(1-delta). Então existe constante absoluta C tal que

    limsup_{n->infty} J_{2m}(n,c,delta)/H
       <= C binom(2m-2,m-1) delta².

O coeficiente C não depende de c,m,delta; o resto antes do limite pode depender de todos. O ponto é a economia de um segundo delta SEM potência de log(1/c) no majorante por setor. Para semiprimos a mesma região custa O(delta H)+o(H), não O(delta² H). Trata-se de controle absoluto pontual de uma região, não uma afirmação de cancelamento entre setores. Se c>3delta a região composta de quatro ou mais fatores é vazia para n grande; o resultado não precisa de tal relação.

## 3. Contagem ponderada de pares de primos com cofator fixado

Na região relevante há exatamente dois primos >R=n^(1-delta), porque R³>(n+1)². Escreva t=d p q, p<q, d livre de quadrados com k=r-2 fatores. Temos d<=(n+1)²/R²<=n^(3delta) para n grande. Todos os fatores de d são menores que R e P^-(t)=P^-(d).

Para 1<=d<=n^(3delta), subintervalo J=(Y1,Y2] de [X,(n+1)²], h'=Y2-Y1, e q1,q2 positivos <=D², D=floor(n^(1/20)), conte pares inteiros a,b tais que R<a<=B=floor((n+1)/sqrt(d)), Y1<dab<=Y2, q1|a,q2|b. Quando B<=R a região é vazia. Para B>R,

    C(q1,q2)=sum_{R<a<=B,q1|a} (floor(Y2/(d a q2))-floor(Y1/(d a q2))).

A parcela sem arredondamento é (h'/(d q1 q2)) log(B/R)+O(H/R) pela soma harmônica. A estimativa de discrepância para os pisos da Etapa 21 pode ser aplicada com a dependência em d agora explícita: escreva a=q1 j, j~P/q1, P>=R/2, P<=n+1. Para Y=Y1 ou Y2, ell>=1, f(j)=ell Y/(d q1 q2 j), temos pelo teste de segunda derivada

    |sum exp(2pi i f(j))|
       << sqrt(ell Y/(d q2 P))
             + sqrt(d q2 P³/(ell Y q1²))
       << sqrt(ell) n^((1+delta)/2)
             + ell^(-1/2) n^(11/20+3delta/2).

Usamos d<=n^(3delta), q2<=n^(1/10), Y~n²; a segunda derivada tem módulo comparável a constante no bloco diádico. A discrepância de Erdős–Turán com corte floor(n^(1/4)) custa O(n^(3/4)+n^(5/8+delta/2)+n^(11/20+3delta/2))=O(n^(3/4)), pois delta<=1/100. A soma centrada de partes fracionárias é limitada pela discrepância integrada. Somar blocos e os dois extremos dá resto O(n^(3/4) log n), uniforme em J,d,q1,q2. Assim não pressupomos equidistribuição de pares de primos.

Para e livre de quadrados <=D², expanda 1_{e|ab} em 3^omega(e) termos pela identidade local 1_{l|ab}=1_{l|a}+1_{l|b}-1_{l|a,b} para l primo. A densidade é g(e)=prod_{l|e}(2/l-1/l²). Use o majorante quadrático de Selberg (pesos da Etapa 30 com suporte <=D, |lambda_e|<=1 e lambda_1=1). Ele vale 1 para os pares de primos ambos >R>D e é não negativo nos demais. O denominador diagonal G(D)=(1/2)log² D+O(log D) para esta g, demonstrado por convolução na Etapa 30. A soma dos erros sobre os pares de pesos custa

    O(n^(3/4) log n sum_{i,j<=D}3^omega(lcm(i,j)))
       = O(n^(17/20) log^5 n),

pois 3^omega(lcm(i,j))<=3^omega(i)3^omega(j) e sum_{i<=D}3^omega(i)<=sum_{i<=D}tau_3(i)<<D log²(2D). A diagonal de Selberg fornece

    # {p<q ambos >R: dpq em J}
       << delta h'/(d log n)+O(n^(17/20) log^5 n).

De fato log(B/R)<=delta log n+O(1/n), e este último erro é absorvido para delta fixo. Se B<=R, a contagem é zero. Integre os superníveis intervalares de W: o integral dos comprimentos é H e o integral de 1 até sup W é constante. Logo

    sum_{p<q, p,q>R} W(dpq)
       << delta H/(d log n)+O(n^(17/20) log^5 n).

Fontes: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2, p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf (p.8 conferida visualmente); Selberg, The general sieve-method and its place in prime number theory, ICM 1950, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf (texto original recuperado; screenshot da página 292 falhou; identidade e pesos específicos já demonstrados na Etapa 30). A contagem deriva das ferramentas clássicas, não é atribuída aos autores como enunciado deles.

## 4. Segundo delta pelo menor primo: integração exata da majorante

Pela Etapa 49, |A(t)|<=2 binom(r-2,(r-2)/2) log P^-(d). Ao multiplicar a cota de pares e somar d, a contribuição dos restos é O_r(n^(17/20+3delta) log^6 n)=o_r(H). Resta controlar

    (1/log n) sum_{d<=n^(3delta),mu²(d)=1,omega(d)=k,P^-(d)>n^c} log P^-(d)/d.

Retirar a condição de produto <=n^(3delta), mantendo todos os fatores <=n^(3delta), só aumenta a soma. Para c<3delta fixo e k>=1 fixo, pelo teorema de Mertens para recíprocos de primos, a medida discreta de massas 1/p no ponto log p/log n, restrita a [c,3delta], converge fracamente a du/u. Os extremos têm massa tendendo a zero. A soma com primos distintos não ordenados tem limite dado pela integral sobre c<=u_1<=...<=u_k<=3delta de u_1 prod du_i/u_i: as diagonais repetidas têm massa o(1), pois sum_{p>n^c}p^-2=o(1). Esta convergência é para parâmetros fixos, sem uniformidade em k ou c(n). Como o integrando é não negativo, para a MAJORANTE integral podemos estender c até zero:

    I_k(B)=integral_{0<u_1<...<u_k<B} u_1 prod du_i/u_i
          = integral_0^B (log(B/u))^(k-1)/(k-1)! du
          = B.

A última igualdade usa a substituição v=log(B/u) e integral_0^infty e^-v v^(k-1) dv=(k-1)!, por integração por partes. A primeira igualdade é Tonelli e simetria dos outros k-1 índices. Esta identidade elimina a perda em log(1/c) que se obteria ao majorar log P^-(d) por 3delta log n antes de somar reciprocais. Portanto o limsup da soma normalizada é <=3delta, independentemente de k,c. Se c>=3delta a soma é vazia. Multiplicar pela cota da seção 3 prova a proposição. Para r=2 não há cofator d>1 e usa-se |A(pq)|<=2 log(n+1), fornecendo O(delta H)+o(H).

Entrada clássica de Mertens: F. Mertens, Ueber einige asymptotische Gesetze der Zahlentheorie, J. reine angew. Math. 77 (1874), 289–338, DOI 10.1515/crll.1874.77.289; consultada exposição de J. C. Lagarias, Euler's constant: Euler's work and modern developments, Theorem 3.3.1. O registro bibliográfico do original foi recuperado; não se alega leitura do fac-símile de Mertens nesta rodada.

## 5. Consequência e limite

Após o corte de cauda da Etapa 49, fixe M. Os termos com 4<=r<2M e dois primos >n^(1-delta) têm soma absoluta O_M(delta² H)+o_{c,M,delta}(H). Incluindo os semiprimos próximos do quadrado, a perda é O(delta H)+O_M(delta² H). O critério da seção 1 ainda permite retirar da MAJORANTE superior os termos não positivos com um único grande primo e menor fator suficientemente grande, sem custo algum. Não devemos confundir retirar termos negativos de uma majorante com provar que a massa absoluta é pequena.

O resultado não controla o corpo dos semiprimos nem os setores positivos com vários primos de tamanho intermediário. Em particular não há cota global abaixo do limiar 2 menos tolerâncias das Etapas 48–49. Não se afirma uniformidade para M crescente junto com n. O ganho é uma cota quadrática pontual numa região e uma restrição de sinal ótima no modelo positivo, não uma nova prova do termo principal. Próximo foco: obter estimativas conjuntas nos setores intermediários que preservem a compensação negativa, em vez de somar apenas os módulos.

## 6. Testes efetivamente executados

O corpo de run em largest_factor_corner_test.js foi executado no ambiente V8 nesta rodada, e sua mesma representação textual é publicada. Não se alega execução separada de Node. Relatório:

    {"vectors":4878,"signCases":130,"dominant":17,"sharp":12,"twoLarge":458,"inclusion":4500,"pairChecks":144,"budget":100,"layerCases":8}

Identidades de maior fator, dois maiores, sinais e exemplos de otimalidade testadas em pesos inteiros; divisibilidade local e contagem por pisos em pequenas janelas comparadas com contagem direta; orçamentos de expoentes em inteiros escalados; identidade discreta da integração por camadas do mínimo em BigInt. A escolha do limite B nas pequenas contagens usa sqrt e os pesos do teste de sinais são inteiros exatos, não logaritmos de primos. Os testes não certificam os limites analíticos, Selberg, Mertens ou van der Corput. Nenhuma originalidade, formalização Lean ou revisão independente estabelecida. Sem merge, PR, build remoto ou gasto externo solicitado. Commit [skip ci]. Legendre e RH continuam em aberto.
