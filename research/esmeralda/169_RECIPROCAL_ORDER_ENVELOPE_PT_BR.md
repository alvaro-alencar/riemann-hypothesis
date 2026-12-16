# Etapa 169 — Envelope recíproco de ordem variável no setor semiprimo intermediário

15/12/2026. HEAD inicial cae412340ba5c14636565dc197b5b82968e5d160 (168); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35 e 166–168. Sem RH, sem reivindicação de prioridade ou revisão independente.

## 1. Resultado

Para a mesma massa absoluta T_Q(v0,v1) da 168 (t=a²pq, p<q primos distintos, coprimo a Q, peso W(t)|A(t)|), agora para .7<=v0<v1<=.9 fixos, obtemos

    T_Q(v0,v1)/H <= (J(v0,v1)+o(1)) C_Q + o(1),
    J(v0,v1)=integral_{v0}^{v1} 2/max(sigma_2(u),sigma_3(u)) du,
    sigma_2(u)=(22-21u)/48,
    sigma_3(u)=(27-26u)/56.

Aqui H=2n+1, C_Q=sum_{(a,Q)=1}a^-2, W(t)=30v²(1-v)² com v=(t-n²)/H. Para a>=2 substitua C_Q por C_Q-1, conservando o erro aditivo uniforme. A norma do setor sf usa C=1. Todos os erros são uniformes em Q arbitrário. Não é uma afirmação de uniformidade relativa em bandas móveis estreitas.

O ponto de troca é u=8/9; sigma_3 domina abaixo e sigma_2 acima. Em particular,

    J(.7,.9) = (56/13) log[(27-26*.7)/(27-26*8/9)]
              +(32/7) log[(22-21*8/9)/(22-21*.9)]
              <3.850.

A constante do envelope da 167 para a MESMA banda, mesmo admitindo todos os pares A^k(1/2,1/2), é >4.194 (prova §4). A do Brun–Titchmarsh clássico é 4 log(3)>4.394. Trata-se de melhoria na majorante, não de uma cota inferior para a massa efetiva.

## 2. Discrepância recíproca de ordem r

Generalizamos a conta de 168, preservando o MMC. Fonte primária: Granville–Ramaré, Mathematika 43 (1996), 73–107, Theorem 9, preprint p.5, https://dms.umontreal.ca/~andrew/PDF/ramare.pdf#page=5 (página efetivamente conferida visualmente nesta rodada). Para r=2,3, B=4(2^r-1), y<=x^(3/5)/5, y<=y'<=2y, o teorema dá

    |sum Lambda(m)e(x/m)| << y^(1-(r+3)/(2B)) x^(1/B) log^(11/4)(16y).

Se a<=L^4, L=log n, I intervalo de primos em [n^.7,n^u], j<=K=n^k, l<=D²=n^(2sigma) e Y extremo de um subintervalo J da janela, use x=jY/(a²l). A condição 5u+6sigma<6 garante o domínio uniformemente para n grande, inclusive j=1 e a máximo. A potência de y é positiva. Após partição diádica e remoção de potências próprias de primos, a soma sobre p tem cota

    n^o(1)[ n^(u+(2-(r+3)u/2)/B) j^(1/B) l^(-1/B) + n^(u/2) ].

Erdős–Turán ponderado por log p e integração para os restos fracionários (incluindo resíduos zero, como 168) dá, para h=|J|,

    C_l=sum_{p in I} log p [floor(Y2/(a²lp))-floor(Y1/(a²lp))]
       = h/(a²l) sum_{p in I}log p/p
         + O(n^o(1)[n^(u-k)
               + n^(u+(2-(r+3)u/2+k)/B) l^(-1/B) + n^(u/2)]).

O erro de truncagem usa a massa total <= n^(u+o(1)). A frequência j é somada com 1/j, dando O(K^(1/B)). Todos os parâmetros são fixos antes do limite.

## 3. Crivo e transferência física

Use a mesma diagonalização de Selberg da 110/168, com xi_1=1, |xi_i|<=1, sum xi_i xi_j/[i,j]=1/G(D), G(D)=log D+O(1). A forma quadrática é não negativa e vale 1 para q primo>D. Como na 168, sum_{i,j<=D}[i,j]^(-1/B) << D^(2-2/B), escrevendo i=gr,j=gs e somando g^(-2+1/B). Os expoentes agregados dos três erros são

    e1=u-k+2sigma,
    e2=u+(2-(r+3)u/2+k)/B+(2-2/B)sigma,
    e3=u/2+2sigma.

Escolha sigma0=(1-u)/2+[((r+1)u/2)-1]/(2B), sigma=sigma0-eps, k=u+2sigma-1+eps, eps>0 pequeno fixo. Substituição exata dá e1=1-eps, e2=1-(2-1/B)eps. Para r=2,3 em [.7,.9], sigma0 e k são positivos para eps suficientemente pequeno, e 5u+6sigma<6 e e3<1; são desigualdades afins, conferíveis nos extremos. O crivo controla a soma de log p por h/(a² G(D)) sum log p/p + o(H), com economia de potência uniforme para parâmetros fixos. q físico>p>D; remover (pq,Q)=1 na majorante é legítimo; manter (a,Q)=1.

Para a<=L^4, p>=n^.7 e p<=n^.9 temos a<p e a²p<n, para n suficientemente grande. Logo q>n e os divisores curtos são exatamente os divisores de a²p. Pela identidade da 167, A(t)=2 log p (positivo EXATAMENTE), não 2log p mais erro de quartetos. A cauda a>L^4 é o(H), por contagem de múltiplos e |A|<=2 tau(a²)log p como na 167–168; essa cauda continua uniforme em Q.

Para cada banda fixa (n^v,n^u], Mertens ponderado dá sum log p/p=(u-v)L+O(1). A partição fixa da janela, com Darboux superior para W, permite passar do crivo à constante 2(u-v)/sigma0(u) vezes C_Q. Somar em a<=L^4 custa somente fatores polilogarítmicos nos erros de potência. Refinar uma malha FINITA de expoentes depois de n->infty, tomar eps->0 e refinar a partição do kernel como na 168. Em cada banda escolher r que maximiza sigma0 no extremo superior. As duas funções são contínuas decrescentes, justificando a integral do §1. Não se assume um teorema uniforme em r crescente ou em parâmetros variando continuamente com n.

## 4. Comparação rigorosa e obstrução residual

Na 167, o denominador equivalente sigma_Iw(u) é (1-u)/2+max_{j<=K}[((j+1)-(j+2)u)/B_j], B_j=4(2^(j+2)-2)+2j+1. Para u>=.7, j=0,1 não dão correção positiva; j=2 dá no máximo .2/61<1/254. Para j>=3, B_j>=127(j-2), pois B_3=127 e os incrementos B_(j+1)-B_j=4*2^(j+2)+2>=130. O numerador <=.3j-.4<=.5(j-2). Logo sigma_Iw(u)<=(1-u)/2+1/254 para todo j e todo u da banda. Já sigma_3-(1-u)/2=(2u-1)/56>=1/140>1/254. Assim a nova cota é estritamente melhor ponto a ponto do que a família inteira examinada na 167. Integrando,

    constante Iw >= integral_.7^.9 2/[(1-u)/2+1/254] du >4.194.

Os decimais são certificados com aritmética racional abaixo. Não há reivindicação sobre outros pares de expoentes ou outros teoremas. O envelope positivo ainda não fecha E_Q/H<2: mesmo esta banda isolada tem majorante 3.850 C_Q. Não há CONTRAEXEMPLO à conjectura; apenas insuficiência do certificado. A combinação de majorantes absolutas continua perdendo os sinais dos setores com quatro ou mais fatores ímpares. R_Q não é afetado.

## 5. Testes executados

Código semiprime_order_envelope_169.js, corpo run executado repetidamente no V8, saídas idênticas:
{"budgets":4002,"iwChecks":42021,"rectangles":10000,"lower":"3849352510731","upper":"3849717330114","oldLower":"4194665661989","scale":"1000000000000","windows":141,"folds":3233,"repeated":284}

4002 verificações racionais dos orçamentos e hipóteses em 2001 pontos para r=2,3; 42021 comparações racionais com a família Iwaniec truncada em j<=20 (a prova para todos j é acima); 10000 retângulos esquerdos e direitos para a nova integral e esquerdos para a inferior da antiga, com escala 10^12 e arredondamento inteiro dirigido. Como os integrandos são crescentes, os certificados dão [3.849352510731,3.849717330114] e limite inferior 4.194665661989 para a constante anterior. Em 141 janelas n=40,44,...,600 foram comparados os vetores inteiros dos coeficientes log p, por enumeração independente de divisores curtos, para 3233 inteiros com núcleo semiprimo na banda e a<p, a²p<=n, dos quais 284 repetidos. O filtro finito é explícito; não é estimativa assintótica. Os cálculos de fatoração usam inteiros pequenos representáveis exatamente; as desigualdades de expoentes usam BigInt. Nenhum teste constitui certificação Lean.

## 6. Saldo

Melhora de constante sobre banda física intermediária, usando ordem adaptada do teorema primário e não só ajuste de eps. Decisão: evitar otimização infinita de majorantes absolutas; atacar cancelamento assinado dos núcleos com quatro ou mais fatores ímpares ou obter um controle conjunto de E_Q. Sem melhoria de R_Q, prova global, limiar efetivo, Lean ou revisão independente. Legendre e RH permanecem em aberto. Nenhuma escrita em main, merge, PR upstream, build remoto solicitado ou despesa externa.
