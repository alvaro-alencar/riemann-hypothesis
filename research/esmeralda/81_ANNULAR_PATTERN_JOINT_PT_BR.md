# Etapa 81 — Variação total de padrões em anel polinomial, com marginais conjuntas

12/12/2026. HEAD confirmado: 49614dd80206333859607caf37257f8671eea832. Lidas 35,38,48,51,62,67,77,79,80. Resultado dedutivo da etapa 80 (por sua vez dependente de 77 e do lema interno 65). Sem RH, mas sem validação independente desse lema. O ganho é controlar padrões EXATOS numa faixa polinomial, simultaneamente com divisores disjuntos impostos, não apenas marginais lineares nem uma nova otimização escalar de rugosidade.

## 1. Enunciado

Conserve X=n², H=2n+1, W(t)=30v²(1-v)², v=(t-X)/H, na janela aberta; A_j(t)=sum_{d|t,d<=n} mu(d)L_j(t,d), L_0=1, L_1=log(t/d²). Fixe delta=10^(-7), inteiro k grande, K=k², c=delta/(8K+12), b=delta/[4(k+1)], y=n^c, z=n^b, R=n^(delta/4). Temos c<b e b/c~2k. Seja P qualquer subconjunto dos primos em (y,z], S(t)={p em P:p|t}. D percorre os livres de quadrados <=R com P^-(D)>z, incluindo D=1. Seja

    m_j(D,S)=sum_{D|t, (t,Q)=1, P^-(t)>y, S(t)=S} mu²(t) W(t) A_j(t),
    B_j^y(D,Q)=sum_S m_j(D,S).

Uniformemente em P e Q<=n^delta, para cada k fixo suficientemente grande,

    sum_D sum_S |m_j(D,S)-1_{S=vazio}B_j^y(D,Q)|
      <= H(log n)^(j-1) U_k + O_k(H exp(-a sqrt(log n))),             (1)

onde a>0 e, com constantes absolutas C,B,M>0,

    U_k=C[2^k c^(-8) B^(2k²+1)/(2k²+1)!
                + c^(-12) [M(1+log k)]^(k+1)/(k+1)!].

Em particular U_k=exp(-(1+o(1)) k log k) para esta expressão majorante (não afirmação sobre o erro real). Primeiro fixe k, depois tome n grande. Com a etapa 80, resulta

    sum_{S!=vazio}|m_j(1,S)| + sum_{D>1,S}|m_j(D,S)|
       <= H(log n)^(j-1) [U_k+C T_K] + O_k(H exp(-a sqrt(log n))),     (2)

T_K=c^(-8) B^(2K+1)/(2K+1)!. Não se afirma erro o(H) para c,b fixos, ou controle de TODOS os padrões até z sem a condição inicial P^->y.

## 2. Inversão truncada e injetividade

Para cada D escolha F_D(S) real de módulo <=1. Para a livre de quadrados suportado em P, escreva c_D(a)=sum_{U subseteq S_a}(-1)^(|S_a|-|U|)F_D(U). Temos |c_D(a)|<=2^omega(a), c_D(1)=F_D(vazio). Ponha T_D(t)=sum_{a|t,omega(a)<=k} c_D(a). Por inversão binomial, T_D=F_D(S(t)) quando r=|S(t)|<=k; sempre |F_D(S(t))-T_D(t)|<=1+3^r<=2*3^r.

Cada a retido satisfaz a<=z^k<=R e aD<=n^(delta/2). A aplicação (D,a)->aD é INJETIVA: os primos de a estão em (y,z], os de D são >z. Portanto

    |sum_D sum_{a>1,omega(a)<=k} c_D(a) B_j^y(aD,Q)|
       <= 2^k sum_{2<=d<=n^(delta/2)} |B_j^y(d,Q)|.

Use a etapa 80 com o parâmetro K=k² (c exatamente o c_K daquela etapa). O lado direito é <=C H(log n)^(j-1) 2^k T_K + O_k(H exp(-a sqrt(log n))). Esta etapa não multiplica o erro pelo número de padrões ou pelo número de D. O termo a=1 subtrai exatamente F_D(vazio)B_j^y(D,Q).

## 3. Cauda física em norma conjunta

O erro restante, em módulo, é majorado por

    sum_t mu²(t) 1_{P^-(t)>y} |W(t)A_j(t)| 2*3^r 1_{r>k} # {D admissíveis:D|t}
      << (log n)^j sum_{X<t<X+H,mu²(t)=1,P^-(t)>y} 12^omega(t) binom(r,k+1).

Os fatores 2^omega(t), 2^omega(t) e 3^r vêm respectivamente de A_j, do número de D, da inversão truncada. Retirar (t,Q)=1 é legítimo somente no majorante positivo. Expanda a binomial em testemunhas h, produtos de k+1 primos distintos em P; h<=z^(k+1)=R. Escreva t=hv. No suporte livre de quadrados (h,v)=1, então 12^omega(t)=12^(k+1)12^omega(v). Mantendo P^-(v)>y e relaxando as demais restrições apenas para majorar, obtenha

    << (log n)^j 12^(k+1) sum_h sum_{X/h<v<(X+H)/h} f_y(v),
    f_y(v)=12^omega(v)1_{P^-(v)>y}, f_y(1)=1.

Shiu com módulo 1, classe 0, alpha=beta=1/4: x=(X+H)/h, comprimento H/h, satisfaz x^(1/4)<H/h<=x para n grande uniformemente em h<=n^(delta/4). f_y é multiplicativa não negativa, f_y(p^e)<=12^e; para todo s>0, f_y(v)<<_s v^s uniformemente em y, separando os finitos primos p com p^s<12. Logo as constantes de Shiu são independentes de y,k,h. Por Mertens, exp(sum_{p<=x} f_y(p)/p)<< (log x/log y)^12 << c^(-12). Assim a soma em v é << H/(h log n) c^(-12).

Mertens também dá sum_{p in P}1/p <= log(b/c)+O(1) <= M0(1+log k), uniformemente em P para n grande (k fixo). A soma de 1/h é <=[M0(1+log k)]^(k+1)/(k+1)!. Absorver 12 em M prova a segunda parcela de U_k. Stirling: log dessa parcela= -k log k+k log log k+O(k+log k), enquanto log(2^k T_K)= -4k² log k+O(k²). Nenhuma constante de Shiu cresce com k; o limiar em n pode crescer.

Some as duas parcelas e escolha F_D(S)=sgn(m_j(D,S)-1_{S=vazio}B_j^y(D,Q)); isso prova (1). Para (2), use a desigualdade triangular e o controle de sum_{D>1}|B_j^y(D,Q)| pela etapa 80. A diferença em S=vazio é incluída em (1), e pode ser descartada em (2).

## 4. Consequência sobre o setor físico E_Q

Para j=1, D=1, S não vazio, nenhum primo da janela possui esse padrão; compostos livres de quadrados de paridade ímpar têm A_1=0 pelo pareamento da etapa 35. Portanto (2) é uma desigualdade sobre massas assinadas da parcela par real, não sobre pesos artificiais. Para P completo em (y,z], ela permite escolher após a janela qualquer coleção de padrões exatos de fatores na faixa, e limita sua contribuição assinada conjunta.

Mais concretamente, defina P_S como a massa positiva W A_1 dos semiprimos distintos com padrão S, N_S como a massa W max(-A_1,0) de TODOS os compostos livres de quadrados de paridade par no mesmo padrão; sempre com P^->y e (t,Q)=1. Semiprimos têm A_1=2 log p_min>0. Logo P_S-N_S<=m_1(1,S), e

    sum_{S!=vazio} max(0,P_S-N_S) <= sum_{S!=vazio}|m_1(1,S)|
                                  <= H U_k+O_k(H exp(-a sqrt(log n))).

O mesmo argumento com D>1 vale para a soma conjunta sobre (D,S), usando (2). Assim, fora de uma tolerância agregada arbitrariamente pequena, a massa de semiprimos em cada padrão não vazio é compensada por massa negativa de compostos COM O MESMO padrão, não simplesmente por compostos arbitrários da janela. Isso é mais forte que cancelamento da marginal de cada primo, pois também impõe a ausência de todos os demais primos da faixa. Não identifica quais compostos fornecem a compensação nem oferece cota inferior de semiprimos. Para um semiprimo cujo menor primo está em (y,z], o padrão é singleton pois o outro fator >z (z²<X). Os primos >z e os compostos totalmente invisíveis à faixa continuam sem controle decisivo. Não se obteve E_Q/H<2, nem nova cota dos quadrados próprios. O expoente b é muito pequeno e varia com a tolerância; não tomar k->infinito com n sem novo argumento uniforme.

## 5. Fontes, testes e integridade

P. Shiu, A Brun-Titchmarsh theorem for multiplicative functions, J. reine angew. Math. 313 (1980), 161–170, DOI 10.1515/crll.1980.313.161, https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/ (registro primário consultado; acesso ao original em https://eudml.org/doc/152201 falhou). P. Pollack, Nonnegative multiplicative functions on sifted sets, and the square roots of -1 modulo shifted primes, https://www.pollack-math.net/brunmultiplicative4.pdf, Teorema A, p.1, conferido visualmente nesta rodada, incluindo a dependência uniforme das constantes. Mertens é a entrada clássica já documentada nas etapas 79–80. A combinação de inversão e norma conjunta foi deduzida aqui; sem reivindicação de prioridade científica.

O corpo de run de annular_pattern_joint_test.js foi realmente executado em V8 antes de publicar, e a representação textual desse corpo foi usada no arquivo. Saída exata: {"windows":31,"configurations":2232,"records":39516,"coefficientChecks":7676160,"pointwiseChecks":298296,"injectivityChecks":120336,"expansionChecks":2232,"dualityChecks":2232,"witnessChecks":23098,"semiprimeChecks":3780836,"budgetChecks":3000}. Fatoração por divisão de teste nas 31 janelas n=50,55,...,200. Três anéis finitos, Q=1,7,35, j=0,1 e k=0,1,2,3 para exercitar exceções; D<=2000 com fatores >z. BigInt para W (denominador H^4 omitido), coeficientes, dualidade e compensação; log substituído por peso aditivo inteiro p%13+1, mantendo o corte d<=n. Os parâmetros finitos são artificiais e não satisfazem necessariamente o orçamento polinomial assintótico. Os testes verificam as identidades de projeção, injetividade, inversão, expansão, testemunhas, cota conjunta e compensação; não certificam a prova analítica, Shiu ou a etapa 80. Não houve execução Node separada, certificação Lean, revisão independente ou limiar efetivo.

Decisão metodológica: usar a norma L1 da etapa 80 como entrada para um crivo de padrões exatos em anel acima do primeiro corte, em vez de tentar impor todos os padrões desde p=2. Legendre e RH permanecem em aberto. Sem merge, PR upstream, build remoto solicitado ou despesa externa iniciada.
