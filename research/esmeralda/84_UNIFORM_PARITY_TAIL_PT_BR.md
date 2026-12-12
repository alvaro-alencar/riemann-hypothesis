# Etapa 84 — Cauda de paridade absoluta uniforme em rugosidade e número de fatores

12/12/2026. HEAD inicial confirmado: 805e59b17570cbc1a1eb3638a0626a4bbe6ae9be (83). Relidos 38, 49–51, 56, 65–67, 72, 77, 79–81, 83. A etapa 49 só permitia fixar c>0 e os setores antes de n->infinito, com perda de m no termo principal e erro dependente de m. Aqui uma amostragem por dois divisores disjuntos exceto pelo menor primo e um nível de crivo adaptado a esse primo removem simultaneamente essas restrições. A estimativa da cauda é incondicional, não usa RH nem os lemas 65/77. Sua aplicação à redução assinada da etapa 79 depende desses lemas.

## 1. Enunciado

Sejam X=n², H=2n+1, B=(n+1)², W(t)=30v²(1-v)² para v=(t-X)/H em [0,1], zero fora, e A(t)=sum_{d|t,d²<t} lambda(d)log(t/d²). Para real z>=2 e inteiro M>=2, defina

    T_M(n,z)=sum_{X<t<B, mu²(t)=1, P^-(t)>z, omega(t)=2m>=2M} W(t)|A(t)|,
    L_z(n)=sum_{z<p<=n+1} 1/p,
    r_m=binom(2m-2,m-1)/binom(2m-1,m-2)
       =m(m+1)/[(m-1)(2m-1)] <=2.

Para qualquer 0<alpha<1/2 fixo, uniformemente em n>=2, z>=2 e M>=2,

    T_M(n,z)/H
       <= 4[1/alpha+O_alpha(1/log z)]
               sum_{m>=M} r_m L_z(n)^(m-1)/(m-1)!
          + O_alpha(z^(2alpha-1) log(2z)).                         (1)

O O na primeira linha pode ser tomado como constante positiva dividida por log z. Em particular, com alpha=1/4,

    T_M/H <= C sum_{j>=M-1} L_z(n)^j/j! + C log(2z)/sqrt(z)       (2)

com C absoluto. Não há dependência oculta de M nem de log n no resto. O mesmo vale para qualquer filtro (t,Q)=1, por positividade, sem restrição em Q. Não se afirma que o resto seja ótimo. O setor de semiprimos não está incluído.

## 2. Lema combinatório com margem multiplicativa física

Para um inteiro t livre de quadrados de 2m fatores, escreva p=P^-(t) e considere todos os C_m=binom(2m-1,m-2) divisores d formados por p e m-2 dos outros primos. Escolha dois subconjuntos disjuntos U,V de tamanho m-2 no conjunto dos 2m-1 primos restantes, uniformemente sobre os pares ordenados. Restam exatamente três primos não escolhidos. Os dois divisores d_1=p prod U e d_2=p prod V satisfazem

    d_1 d_2 = t p/(produto dos três primos restantes) <= t/p².

Consequentemente pelo menos um dos dois satisfaz d_i<=sqrt(t)/p. Cada marginal é uniforme na família de C_m escolhas (cada U tem o mesmo número de parceiros). Logo pelo menos C_m/2 dos divisores satisfazem

    d <= sqrt(t)/p < (n+1)/p.                                   (3)

Quando m=2 os dois subconjuntos são vazios, e a conclusão permanece válida. A comparação usa os produtos reais de primos, não uma aproximação de logaritmos. O complemento t/d tem todos os fatores >p, pois p foi incluído e t é livre de quadrados.

A cota da etapa 49 é |A(t)|<=2 binom(2m-2,m-1) log p. Revisão: por complementação do conjunto par de fatores, A é metade da soma alternada de |log t-2log d|; agrupar os dois menores logs a<=b produz o trapézio max(0,min(2a,a+b-|x|)). Particione o reticulado dos 2m-2 restantes em cadeias simétricas saturadas. Em cada cadeia os argumentos decrescem em passos >=2b; o suporte aberto tem largura <=4b, então no máximo dois termos consecutivos, de sinais opostos, contribuem. Cada cadeia custa <=2a e há binom(2m-2,m-1) cadeias. A referência primária é o Teorema 2, p.192, de de Bruijn, van Ebbenhorst Tengbergen e Kruyswijk, On the set of divisors of a number (1951), https://pure.tue.nl/ws/files/4373475/597494.pdf (página 192 conferida visualmente nesta rodada). A prova do novo lema (3) é elementar e não vem dessa referência.

Multiplicidade (3) e a cota de A dão

    T_M <= 4 sum_{m>=M} r_m sum_{d admissível} log p
                         sum_{v:P^-(v)>p} W(dv),                 (4)

onde d é livre de quadrados, omega(d)=m-1, p=P^-(d)>z, dp<=n+1. Relaxamos apenas condições no cofator e no suporte de uma soma NÃO NEGATIVA. Nenhuma soma sobre m crescente foi trocada com um limite; para cada n há só finitos d, e cada d determina m de maneira única. Este é o ponto que evita acumular restos dependentes do número de setores.

## 3. Crivo adaptativo e erro uniforme

Para cada d use D=floor(p^alpha). Para qualquer intervalo J de comprimento h' dentro da janela, os inteiros v com dv em J e P^-(v)>p são majorados pelo crivo quadrático de Selberg com pesos de suporte e<=D, pois D<=p. A densidade de divisibilidade é 1/e e o erro de contagem de múltiplos é O(1), inclusive para extremos reais. Explicitamente,

    #v <= h'/(d G(D)) + O(D²),
    G(D)=sum_{e<=D} mu²(e)/phi(e)=log D+O(1).

Verificação da forma quadrática: para pesos lambda_e de crivo (distintos da função de Liouville), a forma sum lambda_e lambda_f/[e,f] se diagonaliza como sum_r phi(r)y_r², y_r=sum_{r|e}lambda_e/e. Escolha y_r=mu(r)/(phi(r)G(D)) e inverta por Möbius. Então lambda_1=1, o mínimo é 1/G(D), e

    |lambda_e|= e/[phi(e)G(D)] sum_{k<=D/e,(k,e)=1} mu²(k)/phi(k) <= 1

para e livre de quadrados, e zero caso contrário. A desigualdade segue incluindo em G(D) os termos kf, f|e, (k,e)=1; sum_{f|e}1/phi(f)=e/phi(e). Portanto a soma dos erros é O(D²). A assíntota de G(D) decorre da convolução de 1/e com a função multiplicativa de fatores locais 1 + p^(-s)/(p(p-1)) - p^(-2s)/(p(p-1)); a série dos módulos dos coeficientes com peso 1+log e converge e sua soma assinada é 1 em s=0. Isso dá log D+O(1) por soma harmônica. Não usamos estimativa de distribuição de primos em intervalos curtos. Fonte primária contextual: Selberg, The general sieve-method and its place in prime number theory, ICM 1950, pp.286–292, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 (texto inicial recuperado em busca; abertura direta e screenshot falharam; a forma necessária é demonstrada aqui).

Integre os superníveis de W, que são intervalos; a integral dos comprimentos é H e a integral do erro é O(D²) pois ||w||_infty=15/8. Assim

    sum_{v:P^-(v)>p} W(dv) <= H/[d G(D)] + O(p^(2alpha)).

Uniformemente para p>z>=2, log p/G(floor(p^alpha)) <= 1/alpha+C_alpha/log z (aumente a constante para p pequeno). Somando o termo principal de (4), retire apenas dp<=n+1 e use a desigualdade de simétricas elementares

    sum_{d sf, omega(d)=m-1, z<P^-(d), P^+(d)<=n+1} 1/d
       <= L_z(n)^(m-1)/(m-1)!.

O resto absoluto de (4) é, usando r_m<=2,

    O(sum_{d: p=P^-(d)>z, dp<=n+1} log p * p^(2alpha)).

Agrupe p em faixas diádicas [P,2P), P=2^i z, i>=0. Há no máximo (n+1)/P inteiros d na faixa, pois d<= (n+1)/p; a multiplicidade em m é UM. Logo o custo de toda a faixa é O((n+1) P^(2alpha-1) log(2P)). Somar a série geométrica com peso linear em i custa O_alpha((n+1) z^(2alpha-1) log(2z)). Divida por H; isso prova (1) e (2). Ao contrário da etapa 49, não é necessário fixar c ou m antes de n e o nível D cresce conforme o menor fator de cada divisor.

## 4. Consequência para o corte variável da etapa 79

Por Mertens, L_z(n)=log(log(n+1)/log z)+o(1) quando z->infinito e z<=n+1. Referência clássica: F. Mertens, Ein Beitrag zur analytischen Zahlentheorie, J. reine angew. Math. 78 (1874), 46–62, DOI 10.1515/crll.1874.78.46; registro bibliográfico consultado, o texto integral via EUDML não abriu. A cota (1) em si NÃO precisa de Mertens.

Para o corte da etapa 79, ponha L=log log n, C_A=4A+100, delta=10^-7,

    z=n^(delta log L/(4 C_A L)),
    L_z(n)=log L-log log L+log(4C_A/delta)+o(1).

Escolha M(n)=1+ceil(4(1+L_z(n))). Para k=M-1, k>=4L_z e k->infinito. Por k!>=(k/e)^k e razão entre termos subsequentes <=1/4,

    sum_{j>=k} L_z^j/j! <= (4/3)(e/4)^k -> 0.

Como z->infinito, (2) dá T_{M(n)}=o(H), uniformemente em Q. Assim SOMENTE se a redução assinada da etapa 79 for válida (dependente de 65/77),

    E_Q^sf = sum_{mu²(t)=1, (t,Q)=1, P^-(t)>z,
                  omega(t) par, 2<=omega(t)<2M(n)} W(t)A(t) + o_A(H)

uniformemente para Q<=n^delta. A etapa 79 tinha limite geométrico O_A(L/log L) para omega no setor residual, agora O_A(log L)=O_A(log log log n) basta com erro o(H). Não preservamos necessariamente o erro O_A(H/log^A n) da etapa 79 quando truncamos em M(n); o erro adicional é o(H). Não se compara esta fronteira variável com a redução escalar de potência fixa das etapas 48/80, que já limita o número de fatores para tolerância fixa; a nova contribuição é uniformidade absoluta e nível de crivo adaptado, inclusive com z(n) variável e M(n) crescente. Para z=n^c fixo, após n->infinito e alpha->1/2, (1) também melhora o majorante da etapa 49 para 8 sum_{m>=M}r_m log(1/c)^(m-1)/(m-1)!.

## 5. Testes executados, alcance e decisão

O corpo de run de uniform_parity_tail_test.js foi executado em V8 antes de publicar o mesmo texto no commit 60c3d6877c4fe830728ad445550b14045045deed. Saída:
{"syntheticVectors":210,"disjointPairs":57330,"coefficientChecks":2806,"physicalWindows":58,"integers":65598,"physicalMultiplicity":2596,"realLogChecks":2596,"aggregateChecks":1160,"sieveLevels":36,"sievePointChecks":14400}.

Os vetores sintéticos têm 4 a 16 pesos inteiros ordenados, e testam a multiplicidade com pesos, desigualdade de cada par disjunto e cota do coeficiente. As 58 janelas n=40,51,...,590 e bases adicionais até 3300 usam fatoração por divisão de teste; verificamos a multiplicidade por produtos físicos e as desigualdades agregadas de (4) com a constante universal 8 em vez de 4r_m. No coeficiente artificial, log p é substituído por floor(log2 p)+1 e a parte positiva é calculada nesses pesos, não no corte físico de divisores: a identidade trapezoidal continua válida para pesos positivos ordenados. W usa o numerador BigInt e denominador comum H^4 omitido. A verificação adicional dos logs reais usa ponto flutuante com tolerância 1e-8; não é certificação intervalar. As 36 formas quadráticas de Selberg foram verificadas em BigInt com denominador comum, incluindo inversão, limites de pesos, diagonal ótima e 14.400 verificações em inteiros. O experimento não certifica as assíntotas; não houve execução Node separada, Lean ou revisão independente.

Decisão metodológica: remover a dependência da etapa 49 em m por uma família de pares de divisores quase disjuntos, não por uma nova hipótese sobre distribuição de primos. Obtivemos uma cota pontual real para a cauda da parcela par livre de quadrados, não para todo E_Q. Sem melhora dos quadrados próprios nesta rodada. A parcela de poucos fatores, especialmente semiprimos e compensações, continua sem a cota decisiva E_Q/H<2 com margem fixa. Originalidade, limiar efetivo e verificação independente pendentes. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
