# Etapa 89 — Cadeias não unitárias e majorante do sinal oposto sem alta rugosidade

12/12/2026. Base cd21743cf8bdf18c491dbf377e9aead71a557c94. HEAD, etapas 84, 85, 87, 88 lidos; 81 consultada. A decisão é sair da região de pesos quase iguais da etapa 88, aproveitando os sinais dentro da prova por cadeias da etapa 84. Resultado incondicional quanto a RH, não usa 65/77. Não é uma prova de Legendre/RH nem alegação de novidade científica.

## 1. Cota combinatória unilateral global

Sejam t livre de quadrados, 2m fatores primos distintos p_1<...<p_(2m), m>=3, e a_i=log p_i, T=sum a_i. Mais geralmente consideramos pesos positivos ordenados, inclusive empates. Defina A=sum_S (-1)^|S| (T-2sum_{i in S}a_i)_+, sigma=(-1)^(m-1), O=(-sigma A)_+, a=a_1,b=a_2, N=2m-2, L=T-a-b. A prova da etapa 84 agrupa os dois menores pesos. Para cada subconjunto S dos N restantes, a diferença finita nas duas variáveis menores é

    tau(x)=(x+a+b)_+-(x+b-a)_+-(x+a-b)_+ +(x-a-b)_+
          =max(0,min(2a,a+b-|x|)), x=L-2sum_{i in S} a_i.

Assim A=sum_S (-1)^|S| tau(L-2sum_S a_i). A identidade é exata para todo peso positivo. A função tau é par e tem suporte aberto |x|<a+b. Decomponha o reticulado dos N índices em cadeias simétricas saturadas (De Bruijn–Tengbergen–Kruyswijk). Em cada cadeia o argumento x decresce em passos >=2b; a largura do suporte aberto é 2(a+b)<=4b, logo no máximo dois termos consecutivos não nulos. Se são dois, têm sinais opostos. O módulo da contribuição de cada cadeia é <=2a, como na etapa 84.

Mas uma cadeia UNITÁRIA está no nível N/2=m-1, portanto tem contribuição de sinal sigma ou zero. Não pode aumentar O. Cada cadeia não unitária contém exatamente um subconjunto de cardinalidade m-2, por simetria e saturação. Logo o número delas é B_m=binom(2m-2,m-2). A parte positiva de uma soma não excede a soma das partes positivas, o que dá

    O(t)<= 2 B_m log p_1.                                      (1)

A cota absoluta anterior era 2 binom(2m-2,m-1) log p_1. A razão entre os dois coeficientes é (m-1)/m. Para m par, (1) controla a contribuição POSITIVA, relevante diretamente para a majorante de E_Q; para m ímpar controla a negativa. Não substitui a cota de sinal negativo mais forte para m=3 da etapa 86. Não se afirma que (1) seja ótima.

## 2. Restrição multiplicativa global e amplitude

Defina J=a+b+sum dos m-2 maiores pesos; no modelo físico M=p_1 p_2 prod_{j=m+3}^{2m}p_j, J=log M. Qualquer termo de sinal -sigma tem cardinalidade diferente de m-1; por complementação dentro dos N índices pode ser representado por um subconjunto de tamanho <=m-2 (a paridade é conservada pois N é par, e tau também). Para esse subconjunto S, sum_S a_i<=sum dos m-2 maiores. Portanto

    tau(L-2sum_S a_i)
       <= max(0,a+b-(L-2sum_S a_i))
       <= (2J-T)_+.

Também tau<=2a. Cada cadeia tem no máximo um termo de sinal -sigma ativo, pelos dois termos consecutivos possíveis. A parte de sinal oposto por cadeia não excede aquele termo, ainda que haja uma contribuição de sinal sigma. As cadeias unitárias não contam. Daí a cota mais informativa

    O(t) <= B_m min(2 log p_1, (log(M²/t))_+).                 (2)

Em particular M<=sqrt(t) implica sigma A(t)>=0, sem hipótese de concentração dos pesos. Isso não é consequência da fronteira de rugosidade da etapa 88: tome pesos (a,a,b,...,b) com b>a. Para os N índices restantes, tau só é não nula no nível m-1 (quando b>a), de modo que A=sigma 2a binom(N,m-1), enquanto T-2J=2(b-a)>0. O quociente a/T pode ser arbitrariamente pequeno. Para primos distintos, uma configuração relativa com b>a é aproximável por PNT escolhendo primos em [Y^a,2Y^a] e [Y^b,2Y^b]; a desigualdade estrita de suporte e a continuidade preservam o resultado. Isso não afirma distribuição dessas configurações em janelas individuais.

Obstrução à extrapolação das etapas 86–87: os oito pesos (1,1,1,1,1,3,3,3) têm A=+12, embora o maior não exceda a soma dos dois seguintes e 3 vezes o maior não exceda T=14. Logo as condições necessárias para o sinal NEGATIVO no setor seis não se tornam condições necessárias para o sinal OPOSTO no setor oito. O teste calcula A diretamente; pelo PNT e continuidade o sinal positivo e as desigualdades estritas f<d+e e 3f<T persistem em exemplos de primos distintos. Não é contramodelo a Legendre.

## 3. Consequência aritmética pontual: redução uniforme da capacidade oposta

Use X=n²,H=2n+1,W=30v²(1-v)² para v=(t-X)/H dentro da janela e zero fora. Denote O_{2m}(n,z;Q) a massa W(t)O(t) no setor livre de quadrados com 2m primos, P^-(t)>z, (t,Q)=1. Como na etapa 85, para cada t escolha d=p_1 prod U, com U de tamanho m-2 dentre os 2m-1 outros fatores. Os subconjuntos ruins d p_1>sqrt(t) formam família intersectante: se U,V disjuntos, d_U d_V=t p_1/(produto dos três fatores restantes)<=t/p_1², contradizendo duas escolhas ruins. Erdős–Ko–Rado (N=2m-1, k=m-2) dá no mínimo binom(2m-2,m-2)=B_m divisores bons. Note a coincidência exata desse número com o número de cadeias não unitárias. Por (1),

    O(t)<=2 log p_1 * #bons.

Em contraste com a etapa 85, o coeficiente é 2, não 2m/(m-1). Conte cada t por todos os seus bons divisores e relaxe o complemento apenas em somas não negativas; para cada d, p=P^-(d), d p<=n+1, P^-(t/d)>p (porque t é livre de quadrados). A forma quadrática de Selberg derivada na etapa 84 dá, para 0<alpha<1/2, D=floor(p^alpha),

    sum_{v:P^-(v)>p} W(dv)<= H/[d G(D)]+O(D²),
    G(D)=sum_{e<=D} mu²(e)/phi(e)=log D+O(1).

Pela integração dos superníveis intervalares de W, a integral do comprimento da janela é H e a constante do erro é absoluta (kernel fixo). Como na etapa 85, agrupe p em P<=p<2P: cada d é um inteiro <=(n+1)/P e determina seu menor primo e m unicamente. O erro somado, mesmo sobre TODOS os m>=3, é O_alpha(H z^(2alpha-1) log(2z)), pois 2alpha<1. A soma principal preserva a geometria d p<=n+1. Defina S_m(n,z) como a soma de 1/d sobre d livres de quadrados com m-1 fatores, p=P^-(d)>z, d p<=n+1. Para qualquer coleção de setores I subset {3,4,...}, inclusive dependente de n,

    sum_{m in I} O_{2m}(n,z;Q)/H
      <= 2[1/alpha+O_alpha(1/log z)] sum_{m in I} S_m(n,z)
         + O_alpha(z^(2alpha-1) log(2z)).                      (3)

A cota é uniforme em n,z>=2,Q,I; O da primeira linha pode ser tomado como majorante positivo. Nenhum erro depende do número de setores. A diferença é quantitativa também quando z é variável (não requer a aproximação assintótica de medidas). A restrição mais fina (2) não é preservada pelo relaxamento do cofator em (3); não reivindicamos economia adicional por (2) nesse limite.

Para rho>0 fixo, z=n^rho, use a mesma convergência de medidas de reciprocidade de primos (Selberg 1949, eq.1.4, por soma parcial) da etapa 85. Para m fixo, S_m tende a J_m(rho), a integral geométrica daquela etapa, zero se rho>=1/m:

    J_m(rho)=1/(m-2)! * integral_{rho<=u0, ui>=u0, 2u0+sum ui<=1}
                              du0/u0 prod_i dui/ui.

As fronteiras têm medida nula, as diagonais de primos repetidos têm massa o(1), e há apenas um número limitado de setores pois rho é fixo. Primeiro n->infinito para alpha fixo, depois alpha->1/2. Obtemos

    limsup sup_Q O_{2m}/H <= 4 J_m(rho).                       (4)

A cota absoluta da etapa 85 era [4m/(m-1)] J_m(rho). No setor OITO, onde O=A^+, a constante passa de 16/3 para 4, redução de 25%, válida para qualquer rho>0, incluindo rho bem abaixo da região da etapa 88. Para rho perto da fronteira da etapa 88, sua cota de ordem m+1 pode ser melhor; tomar o mínimo das estimativas aplicáveis. Para setor seis usar também as etapas 86–87. Não é uma redução de 25% de E_Q total, e não controla os setores de sinal predominante positivo (2,6,10,...).

## 4. Fontes e verificações

Fontes primárias efetivamente consultadas e páginas conferidas visualmente: De Bruijn, van Ebbenhorst Tengbergen, Kruyswijk, On the set of divisors of a number (1951), Teorema 2, p.192, https://pure.tue.nl/ws/portalfiles/portal/4373475/597494.pdf ; Erdős, Ko, Rado, Intersection theorems for systems of finite sets (1961), Teorema 1, p.313, https://www.renyi.hu/~p_erdos/1961-07.pdf ; Selberg, An Elementary Proof of the Prime-Number Theorem (1949), eq.1.4, p.305, https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A forma de crivo é derivada na etapa 84. As cotas unilaterais são deduzidas aqui, não atribuídas a esses autores.

O corpo run de nonsingleton_sign_chain_test.js foi executado em V8 antes da publicação da mesma representação textual. Saída: {"chainChecks":1360,"integerVectors":7060,"integerTerms":4969792,"chainVectorChecks":332014,"oldFrontierExcluded":3890,"opposite":538,"capStrict":5111,"physicalVectors":180,"physicalTerms":244800,"physicalWitnesses":19708,"physicalNewRegion":120,"counterA":12,"ratios":[{"m":3,"old":6,"new":4,"saving":0.3333333333333333},{"m":4,"old":5.333333333333333,"new":4,"saving":0.25},{"m":5,"old":5,"new":4,"saving":0.2},{"m":6,"old":4.8,"new":4,"saving":0.16666666666666666},{"m":7,"old":4.666666666666667,"new":4,"saving":0.14285714285714285},{"m":8,"old":4.571428571428571,"new":4,"saving":0.125}]}.

Os testes enumeram vetores inteiros ordenados, vetores determinísticos e configurações de baixa rugosidade para m=3..6, verificam uma decomposição explícita em cadeias, o coeficiente por soma direta sobre TODOS os subconjuntos, a identidade trapezoidal e o majorante de cada cadeia. Para configurações físicas, exp(A) é calculado exatamente por expoentes inteiros dos primos, e (2) e a multiplicidade de bons divisores são conferidas por BigInt. Não há aproximações de logaritmos na decisão de sinal. Não se alega execução separada em Node, teste de distribuição em intervalos curtos, prova automatizada de assíntota ou certificação Lean.

## 5. Limites e decisão

Ganho estrutural: condição de sinal independente de alta rugosidade, majorante unilateral uniforme, ligação exata entre quantidade de cadeias não unitárias e testemunhas de crivo. Oito fatores positivos podem ser reduzidos com constante melhor em toda faixa de rugosidade; não se deduz a desigualdade global E_Q/H<2. A concentração de grandes fatores, sem tratar os setores de sinal predominante positivo, não resolve o problema. A próxima direção é integrar a condição (2) com a geometria dos testemunhos de crivo sem perder a restrição no complemento. Não houve nova melhoria de quadrados próprios, revisão independente, avaliação de originalidade ou limiar efetivo. Legendre e RH permanecem em aberto. Sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
