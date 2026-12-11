# Etapa 58 — Equidistribuição da fase quadrática e obstrução conjunta dos dois momentos

11/12/2026. Base eda07037fe3fdcb1a3996ffcd85b75ebf87b8720, HEAD confirmado; lidas Etapas 34, 35, 39, 40 e 55–57. Resultado incondicional em relação a RH, agregado sobre blocos diádicos de janelas, não pontual. Fecha a limitação de kernel da Etapa 57 e inclui o setor par de semiprimos. Sem reivindicação de prioridade.

## 1. Enunciado

Sejam X=N², Y=4X, n(t)=floor(sqrt(t)), H=2n+1, v(t)=(t-n²)/H, u(t)={sqrt(t)}. Seja w contínua, não negativa, integral 1 em [0,1], w(0)=w(1) (em particular o kernel original 30v²(1-v)²). Ponha W(t)=w(v(t)). Denote por C_w e S_w respectivamente a contagem e a massa logarítmica dos primos em X<t<Y com esse peso. Fixe 0<=c<=1/4. Defina as capacidades:

    M2_w = sum_{X<pq<Y, p<q primos, p>n(pq)^c} W(pq) 2 log p,
    M3_w = 2 sum_{X<pqr<Y, p<q<r primos, r<pq, p>n(pqr)^c} W(pqr).

M2_w é uma parcela POSITIVA real de E_Q quando os semiprimos são coprimos a Q. Para Q fixo, excluir seus fatores não muda o limite (trivial para c>0; para c=0 use a cauda de pequenos p abaixo). Não é o resíduo inteiro, que é assinado. M3_w é a capacidade de reposição da contagem pela diminuição de pesos nos triplos, porque A0(pqr)=-2. Com a=c/2:

    S_w ~ 3X, C_w ~ 3X/log X,
    M2_w / S_w -> L2(c) = 2 log(2(1-a)),
    M3_w / C_w -> L3(c) = 2 I(a),

com I da Etapa 57. Para c=1/4, L2=1.1192315758708453 e L3=1.0722001188 (última aproximação da Etapa 57). Para c=0, L2=2 log 2 e L3=zeta(2). Ambos >1 para todo 0<=c<=1/4. O limite vale para cada kernel fixo da classe, e simultaneamente para uma família FINITA de tais kernels; não se alega uniformidade sobre kernels que variam com N.

## 2. Transferência da fase: lema bilinear com economia de potência

Escreva e(z)=exp(2 pi i z). Se U,V>=1, UV comparável a X, U>>sqrt X, e |alpha(a)|, |beta(b)|<=1, considere

    B = sum_{a~U,b~V; X<ab<4X; a>b} alpha(a) beta(b) e(k sqrt(ab)),

para k inteiro não nulo fixo. Os blocos ~ têm extremos de razão limitada, e a>b pode ser omitida. Por Cauchy-Schwarz em a, estendendo a soma de quadrados a todos os inteiros do bloco, a diagonal em b custa O(UV); para b!=b', d=|b-b'|, a fase da correlação é k(sqrt b-sqrt b')sqrt a. A interseção das condições de suporte para b,b' é um INTERVALO de a (inclui a>max(b,b') se necessário). A segunda derivada tem sinal constante e módulo comparável a |k| sqrt X d/(V U²), pois |sqrt b-sqrt b'|=d/(sqrt b+sqrt b').

O teste de segunda derivada de van der Corput fornece, uniformemente inclusive para subintervalos,

    |sum_a e(k(sqrt b-sqrt b')sqrt a)|
        <<_k X^(1/4) sqrt(d/V) + U X^(-1/4) sqrt(V/d).

Somando sobre todos os pares, usando no máximo O(V) pares para cada d, sum_{d<=O(V)} sqrt(d)=O(V^(3/2)) e sum d^(-1/2)=O(sqrt V), segue

    |B|² <<_k U [UV + V² X^(1/4) + UV² X^(-1/4)]
    |B|²/(UV)² <<_k 1/V + X^(1/4)/U + X^(-1/4).

Logo se V>>X^gamma para gamma>0 fixo, B=O_k(X^(1-min(gamma,1/4)/2)). Não há hipótese sobre cancelamento dos coeficientes nem RH. Para triplos com maior primo r, V>>X^(1/3), U>>sqrt X, obtemos O_k(X^(7/8)) por bloco. Para semiprimos com menor primo >X^a, V>>X^a, obtemos uma economia de potência dependente de a>0. Esse é um controle de fase GLOBAL, não de cada janela, nem de uma frequência k que cresce com X.

Fonte do teste: Graham e Kolesnik, Van der Corput's Method of Exponential Sums, Theorem 2.2 p. 8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf (texto e página visual conferidos). A estimativa bilinear foi derivada acima.

## 3. Aplicação aos triplos

Primeiro a>0 fixo. Congele o corte em p>X^a; a diferença em relação a p>n(t)^c está contida em X^a<p<4^a X^a, com massa o(X/log X) pela demonstração de fronteiras da Etapa 57. Particione o maior primo r em blocos diádicos [R,2R). Descarte os triplos com q>=R: satisfazem 1<=r/q<=2. Suas coordenadas logarítmicas v_q e w_r diferem O(1/log X), e o argumento de fronteira da Etapa 57 mostra que há o(X/log X) desses triplos. Em detalhe, para qualquer epsilon>0 fixo, a faixa expandida de pares (log p/log X,log q/log X) tem largura O(epsilon) junto à reta v=1-u-v, e o majorante de #r e as medidas de reciprocidade de primos da etapa anterior dão limsup normalizado O_a(epsilon). Faça epsilon->0 depois de X->infinito.

Nos triplos restantes, ponha a'=pq. A condição p<q<R e p>X^a depende SOMENTE de a': sua fatoração é única, logo alpha(a') é indicador 0 ou 1. O r primo é beta. A condição r<pq é a'>r, e X<a'r<4X implica a' entre X/(2R) e 4X/R. Como r é o maior fator e r<sqrt(t), temos X^(1/3)<r<2sqrt X, de modo que R>>X^(1/3) e X/R>>sqrt X. O lema da seção 2 dá economia X^(-1/8) por bloco. Somando O(log X) blocos e acrescentando a fronteira,

    sum_{triplos admissíveis} e(k sqrt(t)) = o(X/log X), k!=0 fixo.

O modo zero é (3X/log X)(I(a)+o(1)) pela Etapa 57, que usa TNP clássico. Para c=0, retire temporariamente p<=X^epsilon. A demonstração da seção 2 da Etapa 57 limita sua contagem por O((epsilon+o(1))X/log X), com constante absoluta para epsilon<=1/8. A mesma cota vale para o módulo do somatório exponencial. Fazendo epsilon->0, obtemos o caso c=0. Não se afirma que a contribuição de fronteira tenha economia explícita de potência.

## 4. Aplicação aos semiprimos (setor par)

Para a>0 fixo congele p>X^a. Se X<pq<4X e p<q, q>sqrt X e p<2sqrt X. Particione os dois primos em blocos diádicos, O(log² X) pares; só blocos com UV comparável a X contribuem. Use U~q, V~p, beta(p)=2 log p/(log X) (uniformemente limitada), alpha(q) indicador de primo. A condição q>p é a do lema. Para k!=0, multiplicando a cota pelo fator log X e somando blocos,

    sum_{semiprimos admissíveis} 2 log p e(k sqrt(pq)) = o(X).

O modo zero é calculado diretamente por TNP. Para X^a<p<sqrt X, a condição q>p é automática se q>X/p, e uniformemente

    #q em (X/p,4X/p) = (3+o(1))X/[p log(X/p)].

A faixa sqrt X<=p<2sqrt X tem O(X/log² X) pares de primos, logo peso O(X/log X). O corte p>n(t)^c em vez de p>X^a custa o(X), pelo mesmo majorante e soma de log p/p na faixa X^a<p<=4^a X^a. Assim, por TNP/Mertens e soma parcial, com u=log p/log X,

    (1/(3X)) sum_{semiprimos admissíveis} 2 log p
         -> integral_a^(1/2) 2 du/(1-u) = 2 log(2(1-a)).

Para a=0, a massa de p<=X^epsilon é O((epsilon+1/log X)X): use #q<< X/(p log X) uniformemente nessa faixa para epsilon<=1/8 e sum_{p<=X^epsilon} log p/p << 1+epsilon log X. A mesma cota vale para o módulo exponencial. Novamente primeiro X->infinito, depois epsilon->0. Isso prova também o modo zero e todos os modos fixos para c=0. A identidade A(pq)=2 log p da Etapa 35 confirma o sinal e a normalização. Não usamos estimativa de primos em uma janela individual.

## 5. Do modo de Fourier ao kernel original

A identidade exata v-u=(u²-u)/(2n+1) mostra |v-u|<=1/(4H). Portanto w(v)-w(u)=o(1) uniformemente em X<t<4X por continuidade uniforme. Para o kernel original, |w'|<=15, logo erro <=15/(4H). Multiplicado pelas massas totais (O(X) ou O(X/log X)), isso é desprezível na escala correspondente. Para w periódico contínuo, aproxime uniformemente por polinômios trigonométricos, por exemplo Fejér; o modo zero dá a integral de w, e cada modo não zero desaparece pelas seções 3–4. Não se troca uma soma infinita sem controle: primeiro fixe o polinômio, faça X->infinito, depois o erro de aproximação->0.

Para os primos, a equidistribuição clássica de {sqrt p} segue do teorema de D. I. Tolev, On the joint distribution of the fractional parts of different prime powers, caso l=1, alpha=1/2, https://www.mathnet.ru/links/a4c4904ab9d531e82944f2fccdcc0cae/rm1951_eng.pdf, pp.192–193. Enunciado recuperado no texto, mas a tentativa de inspeção visual da página redirecionou ao portal Math-Net. Usamos somente equidistribuição, sem taxa. Subtrair as assíntotas até 4X e até X dá C_w~3X/log X; substituir log p por log X+O(1) dá S_w~3X. Isso estabelece os limites da seção 1 sem RH. Em particular a obstrução da Etapa 57 não era artefato do kernel uniforme.

## 6. Contramodelo agregado conjunto, com peso independente da fase

Para 0<=c<=1/4 fixo, L2(c)>=2 log(7/4)>1, L3(c)>1 pela Etapa 57 (I(1/8)>1/2). Defina uma função artificial b(t) global:

    b=0 nos primos;
    b=1+1/L2(c) nos semiprimos distintos admissíveis;
    b=1-1/L3(c) nos triplos equilibrados admissíveis;
    b=1 nos demais inteiros.

Todas as condições de admissibilidade usam n(t), não N e nem u(t) ou v(t). Temos 0<=b<=2. Nos semiprimos A0=0; nos triplos A=0 e A0=-2; nos primos A=log p, A0=1. Logo

    sum_{X<t<4X} (b(t)-1) W(t) A(t) = -S_w+M2_w/L2(c)=o(X),
    sum_{X<t<4X} (b(t)-1) W(t) A0(t) = -C_w+M3_w/L3(c)=o(X/log X).

Estas identidades valem para cada kernel fixo da classe, com o MESMO peso artificial b. Também valem com restrição (t,Q)=1 para Q fixo: a remoção de primos divisores de Q é irrelevante e a perda de semiprimos/triplos com menor fator fixo é o(X) ou o(X/log X), respectivamente, pelas caudas já demonstradas. O peso deixa os quadrados próprios físicos intactos, porque só modifica inteiros livres de quadrados. Nos modificados C(t)=A(t) para a correção da Etapa 40. Não se afirma que a convolução reponderada preserve a multiplicatividade. Não preserva necessariamente somas exatas em cada janela, nem marginais de cofatores longos, nem todos os módulos crescentes. A escala o(X) é agregada sobre N janelas, e NÃO implica erro o(H) em cada janela. O modelo não é contraexemplo a Legendre: explicita insuficiência de testes agregados inclusive resolvidos em fase. Separadamente, M2>S_w e M3>C_w no agregado não implicam que ambas as condições ocorram na mesma janela.

## 7. Experimentos executados

Dois scripts Node.js independentes, corpos de run efetivamente executados em V8 nesta rodada antes da publicação. SPF até 4.194.304. Quatro blocos N=128,256,512,1024 (1.920 janelas). Corte c=1/4, modos k=1,2,3,4. Fatoração por SPF e enumeração por cofatores independentes, contagens exatas em inteiros representáveis; energia, logs, kernel e fases em ponto flutuante, sem certificação intervalar.

- phase_triple_transfer_test.js: 164329 triplos equilibrados (antes do corte) e verificações da cota de diferença de kernel, 102939 produtos retidos confirmados por enumeração independente, 28 verificações da expansão da energia com os intervalos de suporte exatos. Máximo observado H|w(v)-w(u)| entre 1.0734 e 1.0741, inferior ao limite analítico 3.75. No bloco N=1024, 75664 retidos e 12551 na faixa de fronteira q>=R. Magnitudes normalizadas dos quatro modos retidos: 0.00289961, 0.00123772, 0.00248317, 0.00167433.
- phase_semiprime_transfer_test.js: 514370 semiprimos com corte congelado confirmados independentemente, sem duplicação. No bloco N=512, a troca do corte afetou 11110 semiprimos (e 2829 triplos no outro script); isso destaca a importância da distinção entre teste finito e limite assintótico. No bloco N=1024 a magnitude normalizada dos quatro modos logarítmicos: 0.00168264, 0.00202923, 0.00136043, 0.00053934 (denominador peso logarítmico do corte móvel, coincidente neste bloco).

Tabela das capacidades reais para c=1/4:

| N | M2/S uniforme | M2/S suave | M3/C uniforme | M3/C suave |
|---:|---:|---:|---:|---:|
|128|0.936090|0.943112|0.626023|0.626978|
|256|0.990221|0.980953|0.749544|0.754993|
|512|0.989676|0.988818|0.748090|0.749037|
|1024|1.022290|1.020212|0.824740|0.826765|
|limite provado|1.119232|1.119232|1.072200|1.072200|

O bloco maior ainda NÃO reproduz capacidade conjunta >1; a passagem ao limite é a demonstração analítica, não uma extrapolação dos testes. Nenhuma certificação Lean ou revisão independente. Os testes não demonstram a cota de van der Corput nem a assíntota. Não há builds remotos solicitados. Decisão: a nova economia de fase deve ser útil para testar marginais globais por cofator, mas as próprias marginais de fase agregadas já se mostram insuficientes. Para uma cota pontual, priorizar informação conjunta por cofator e por janela ou uma estimativa de grandes desvios que não dependa apenas de momentos agregados. Legendre e RH continuam em aberto.
