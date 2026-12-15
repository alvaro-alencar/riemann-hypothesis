# Etapa 167 — Orçamento pontual semiprimo por pares de expoentes de Iwaniec

15/12/2026. HEAD inicial 32eff066b98c6eb5721b104f1a519c97403707ed (166), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 34–35, 22, 30, 110–113, 120, 123, 145–146, 157, 162–163, 165–166 (partes pertinentes). Voltamos à massa física positiva de semiprimos; não refinamos novamente os expoentes do crivo assinado. Sem RH ou reivindicação de prioridade.

## 1. Enunciado

Na notação da 35, H=2n+1, L=log n, W(t)=30v²(1-v)² no suporte, C_Q=sum_{(a,Q)=1}a^-2. Para c<1 fixo, considere a massa ABSOLUTA F_Q(c) sobre t=a²pq na janela, p<q primos, p<=n^c, (t,Q)=1, com peso W(t)|A(t)|. A decomposição por núcleo semiprimo é única. Denote F_Q^rep(c) a mesma massa com a>=2. Defina para k>=0

    d_k=2^(k+2)-2, B_k=4d_k+2k+1,
    D_k(u)=1-u+2[(k+1)-(k+2)u]/B_k,
    D_*(u)=max_{0<=k<=K}D_k(u),
    G_K(c)=4 integral_0^c du/D_*(u).

Escolha K FIXO com c<(K+1)/(K+2). Então, uniformemente em Q arbitrário,

    F_Q(c)/H <= (G_K(c)+o(1)) C_Q + o(1/(L log L)),
    F_Q^rep(c)/H <= (G_K(c)+o(1))(C_Q-1)+o(1/(L log L)).        (1)

A mesma cota vale para a soma assinada (em particular para o setor sf, substitua C_Q por 1 e retire o erro de cauda). Em qualquer banda de u=log p/L contida em [0,c], o principal pode ser substituído pela integral na banda, com erro aditivo o(1) vezes a mesma série em a. Não se afirma uma cota relativa uniforme em bandas muito estreitas. Como D_K(u)>1-u em todo [0,c], G_K(c)<-4 log(1-c), o majorante clássico de Brun–Titchmarsh para o peso 2log p (cf. 22, que usa peso log p em outra redução).

Em particular, K=1, c=17/40=.425, dá

    G_1(17/40) <= 1.923524504903 < 1.924,
    -4 log(1-17/40) >= 2.213478122848 > 2.21.

Os limites decimais são certificados por somas de Riemann racionais dirigidas, §5; não são resultados de amostragem de primos. Este setor, incluindo repetidos, cabe abaixo de 2H para primorial suficientemente grande, enquanto o majorante clássico do mesmo setor não dá isso. NÃO se conclui que F_Q(1) ou E_Q/H<2.

## 2. Entrada externa e transferência uniforme

Iwaniec, On the Brun-Titchmarsh theorem, J. Math. Soc. Japan 34 (1982), pp.95–123, Theorem 14, p.121 e a fórmula imediatamente posterior, DOI 10.2969/jmsj/03410095, fornece, para theta FIXO em (0,1) e um par de expoentes clássico (kappa,lambda),

    pi(x+x^theta)-pi(x) <= (2+eps)x^theta/[eta(theta) log x],
    eta(theta)=theta+[ (1-lambda+2kappa)theta-kappa ]/(3-lambda-kappa/2)

quando eta(theta)>theta e x suficientemente grande. Usamos os pares A^k(1/2,1/2)=(1/d_k,1-(k+1)/d_k); a fórmula segue por indução de A(kappa,lambda)=(kappa/(2kappa+2),(kappa+lambda+1)/(2kappa+2)). São pares clássicos, não a conjectura de pares de expoentes. Folgas fixas em theta e eps absorvem a convenção de perdas arbitrariamente pequenas nos expoentes. Com theta(u)=(1-u)/(2-u), multiplicar eta(theta(u)) por 2-u dá EXATAMENTE D_k(u). A condição D_k(u)>1-u equivale a u<(k+1)/(k+2).

Ponha T=L^4, M=ceil L. Para a<=T, p<=n^c, subdivida a janela de t em M intervalos iguais. Para cada pedaço, x=(n²+jH/M)/(a²p) e h=H/(Ma²p). Temos log x=(2-u)L+O(log L), log h=(1-u)L+O(log L), uniformemente, incluindo p fixo. Não aplique Iwaniec com theta variável sem prova de uniformidade. Fixe primeiro uma malha FINITA em [0,c]. Em cada intervalo de u escolha o k que maximiza D_k no extremo direito, e theta' fixo ligeiramente menor que theta desse extremo. Como D_*(u)-(1-u) tem mínimo positivo em [0,c], a malha e as folgas podem ser escolhidas para manter eta(theta')>theta'. Todos os k,theta' são fixos; h/x^theta' tende uniformemente a infinito, com economia de potência. Cubra (x,x+h] por ceil(h/x^theta') intervalos consecutivos de comprimento x^theta', iniciados em y>=x; cada um contido em (y,y+y^theta']. Excesso <x^theta'=o(h) e log y/log x->1 uniformemente. O limiar do teorema é atingido uniformemente porque a malha é finita e x->infinito.

Aplique Iwaniec em cada cobertura; multiplique pelo máximo do kernel no pedaço e some. A soma de Darboux de W em M pedaços é 1+O(1/M). Por continuidade de todas as funções envolvidas, depois de tomar n->infinito, refine a malha, theta' e eps. Equivalentemente, para cada tolerância fixa a cota uniforme abaixo vale com esse acréscimo para n grande:

    2log p sum_{q primo} W(a²pq)
      <= [4/D_*(u)+o(1)] H log p/(a² p L).                 (2)

O o(1) superior é uniforme em a<=T e p<=n^c; a prova usa apenas limites sucessivos, não Iwaniec com parâmetro tendendo a um limite dentro de seu teorema. Não se impõe q>p nem coprimalidade nessa majorante positiva.

## 3. Transferência ao coeficiente centrado e aos quadrados do núcleo

Para a<=T, p<=n^c, vale a²p<=n para n grande, portanto q>n em toda representação física. Os divisores curtos são exatamente os divisores de m=a²p (q não divide m). O único expoente ímpar de m é em p, e sum_{d|m}lambda(d)=0. Expandir log d na fatoração mostra que A(t)=2(v_p(a)+1)log p>0, inclusive p|a: a soma alternada j(-1)^j de j=0..2v_p(a)+1 vale -(v_p(a)+1); os outros fatores de soma alternada valem 1. Isso evita introduzir tau(a²) no principal, diferentemente de majorar os quartetos todos em módulo.

Para o termo 2log p, some (2) com a fixo. Mertens ponderado sum_{p<=x}log p/p=log x+O(1) (também deduzido na 111 via log(floor(x)!), Chebyshev e Stirling). Como 1/D_* é Lipschitz por partes e crescente no compacto, soma parcial dá

    (1/L) sum_{p<=n^c} (4/D_*(log p/L))log p/p = G_K(c)+O_c(1/L).

A mesma estimativa de erro vale uniformemente em subbandas. A contribuição extra de v_p(a) é O_c(H log a/(a² L)), pois sum_{p|a} v_p(a)log p/p <= log a. Para a<=T isso custa o(H/a²), uniformemente. Mantemos (a,Q)=1 e descartamos (pq,Q)=1 somente na majorante; a soma sobre a>=2 fica multiplicada por C_Q-1, não por C_Q.

Para a>T, use |A(a²pq)|<=2 tau(a²)log p (agrupamento de quartetos 111, também quando p ou q divide a); para lembrar a prova: há no máximo tau(a²) quartetos, cada segunda diferença de valores absolutos dividida por 2 tem módulo <=2log p. Conte múltiplos de a² por H/a²+1 até n^(2/3); acima fixe b=pq<=O(n^(2/3)), com no máximo um a no intervalo (n/sqrt b,(n+1)/sqrt b). Como tau(a²)<<a^(1/8), a cauda absoluta total é O(L[H T^(-7/8)+n^(3/4)+n^(19/24)]), incluindo todos os repetidos, uniforme em Q. Para T=L^4 ela é o(H/(L log L)). Isso prova (1), sem estimar a cauda por uma hipótese de distribuição. R_Q, que contém Lambda(m) e não este coeficiente de paridade par, é uma soma diferente.

## 4. Duas consequências e uma obstrução

(i) Na 112 §2, a perda adaptativa L_Q=U_1-U_Q dos semiprimos sf com Q<=n^D, D fixo, tinha coeficiente 4 em log L/L. Para p<=L^3, (2) com a=1 dá coeficiente 4/D_*(0)=36/11+o(1), pois u=o(1) e D_0(0)=11/9 maximiza D_k(0) para K=1. Na união de fatores de Q, sum_{p|Q,p<=L^3}log p/p <= log L+O_D(1); p>L^3 custa O_D(H/L²+L) por contagem de inteiros, e q|Q, q>n custa O_D(L), pois há no máximo quatro p por q. Logo

    sup_{Q<=n^D}(U_1-U_Q)/H <= (36/11+o_D(1)) log L/L.

Redução de 18,18% na constante da cota, não na perda medida. Não implica que algum Q realize a cota.

(ii) Localização condicional apenas às deduções INTERNAS de 34–35 e 146, sem RH: fixe Q primorial até z=1000 ANTES de n->infinito, C_Q-1<=1/z. Em uma eventual janela sem primo, 34–35 dão E_Q/H>=2C_Q-(36/11)(C_Q-1)-o(1) pela cota 146 de R_Q e pelas potências próprias desprezíveis. Retirando somente o setor semiprimo p<=n^.425 de (1), a soma assinada de TODOS os setores restantes deve ser

    >= .076-(14/11+1.924)(C_Q-1)-o(1) > .072

para n suficientemente grande. Não há cota superior desse restante. É uma condição necessária mais localizada, não prova de ausência de lacunas; a aplicação depende da assíntota interna 34 ainda sem revisão independente.

(iii) Tentativa de melhorar diretamente R_Q pelo mesmo parâmetro falha: para theta=1/2, eta(1/2)=1/2+(1-lambda)/[2(3-lambda-kappa/2)]. Em todo retângulo 0<=kappa<=1/2<=lambda<=1, a razão cresce com kappa e decresce com lambda. Logo eta<=1/2+1/9=11/18, com igualdade no par (1/2,1/2). Nenhuma otimização de pares dentro da fórmula de Iwaniec em theta tendendo a 1/2 por baixo melhora a constante 36/11 da 146. Isso não exclui outros teoremas, outros métodos ou a possibilidade de uma constante verdadeira menor. O ramo theta>1/2 não pode ser usado para cobrir intervalos de comprimento abaixo de sqrt(x) com excesso relativo desprezível.

## 5. Evidência reproduzível e fontes

Código semiprime_iwaniec_envelope_167.js: corpo run executado duas vezes no V8 antes de publicar, saídas idênticas:
{"recurrences":32,"formulas":16000,"squareBarrier":10201,"riemannRectangles":10000,"upperScaled":"1923524504903","oldLowerScaled":"2213478122848","scale":"1000000000000","folds":8399,"repeated":2637,"overlap":740}

Para o certificado de G_1(17/40), use N=10000 retângulos direitos (1/max(D0,D1) é crescente), arredondando cada contribuição 4*(17/40N)/D_* para CIMA em escala 10^12. Para a comparação clássica use retângulos esquerdos de 4/(1-u) e arredondamento para BAIXO. Todos os produtos, comparações e arredondamentos são BigInt; as desigualdades decimais acima decorrem dos inteiros retornados. As 16000 identidades testam a transformação dos pares; 10201 pontos de uma malha racional testam a barreira em theta=1/2 (a prova por monotonicidade é independente da malha). Para 8399 inteiros de 68 janelas n=15,20,...,350 com q>n, o vetor de coeficientes inteiro de todos os log primos foi calculado independentemente por enumeração de divisores d<=n e comparado ao vetor da identidade A=P; 2637 casos repetidos, 740 com p|a. Não houve comparação aproximada de logaritmos. Não se trata de certificação do teorema analítico ou de teste da assíntota.

Fonte primária Iwaniec: https://projecteuclid.org/journals/journal-of-the-mathematical-society-of-japan/volume-34/issue-1/On-the-Brun-Titchmarsh-theorem/10.2969/jmsj/03410095.pdf#page=27 (texto indexado integral da p.121 recuperado; acesso direto retornou iframe, J-STAGE indisponível e screenshot não resolvido, sem alegar inspeção visual). Cassaigne–Drappeau–Ramaré, Notes on the domain of exponent pairs, p.1 eqs.(1),(3), https://drappeau.perso.math.cnrs.fr/documents/ExpPairsNote.pdf (imagem efetivamente conferida). As deduções para a soma centrada, a malha uniforme e a otimização do coeficiente são do presente caderno, não resultados atribuídos aos autores.

## 6. Saldo

Ganho pontual real no setor semiprimo: extensão do intervalo de p em que a cota superior cabe abaixo de 2H, coeficiente explícito para repetidos e para a perda adaptativa. Sem melhoria do orçamento R_Q; identificada a obstrução algébrica exata à otimização da mesma fórmula de Iwaniec nesse setor. Não se obteve E_Q/H<2, limiar efetivo, revisão independente ou certificação Lean. Legendre e RH permanecem em aberto. Nenhum force, merge, PR upstream, build remoto solicitado ou despesa externa. Main não é alvo de escrita.
