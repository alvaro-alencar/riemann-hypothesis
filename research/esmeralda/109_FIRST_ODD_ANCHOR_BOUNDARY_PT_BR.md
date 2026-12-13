# Etapa 109 — Retirada da primeira âncora pequena e cota explícita dos semiprimos do núcleo

13/12/2026. HEAD inicial 109b773a9471a7c3ee61995b7fb06c5de654fb4f (108); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 50–51, 82–84, 93–96 (partes pertinentes), 105, 107–108 e consultada 62. A decisão é não tentar ampliar já o lema recíproco para q grande: na região mista (p pequeno, q grande), crivar o cofator rugoso inteiro basta. A nova estimativa mista e a cota semiprima são independentes de 105–108; a conclusão assinada global sobre a primeira âncora reutiliza 108, sem revalidar integralmente seu lema analítico. Não pressupomos RH.

## 1. Resultado

Sejam N<=n<2N, H=2n+1, W_n(t)=30v²(1-v)², v=(t-n²)/H, na janela aberta, zero fora; A(t) e E_Q da etapa 35. Escreva t=a² B, B livre de quadrados, sem exigir gcd(a,B)=1. Para lambda(t)=+1 na janela, B tem número par positivo de fatores primos. Sejam p<q os dois menores primos de B (não necessariamente os menores primos de t), E_{p,q;Q} a contribuição real da etapa 108.

Para Q=1 ou primorial FIXO, e qualquer Z=N^o(1), Z>=2,

    sup_{N<=n<2N} (1/H) sum_{p<=Z, q>p} |E_{p,q;Q}(n)| = o(1).       (1)

Há ainda constantes absolutas C,kappa,delta0>0 tais que, para 0<delta<=delta0 fixo,

    limsup_{N->infty} sup_{N<=n<2N}
        (1/H) sum_{p<=N^delta,q>p} |E_{p,q;Q}(n)| <= C delta^kappa.    (2)

O ganho frente a 108 é retirar TODA restrição à segunda âncora q quando a primeira é suficientemente pequena. Inclui fatores repetidos, semiprimos e núcleos com dois primos, sem limite no número de fatores. Não é cota de soma dos módulos por inteiro na região q pequena, nem cota da totalidade de E_Q. Para Q arbitrário fixo, a seção 5 estabelece separadamente, para 0<delta<1,

    limsup sup_n (1/H) sum_{omega(B)=2, p<=N^delta,(t,Q)=1}
                          W_n(t)|A(t)| <= 4 C_Q log(1/(1-delta)),    (3)

com C_Q=sum_{(a,Q)=1}a^-2. Esta última não depende do lema recíproco nem de 108 analítica.

## 2. Peso de um inteiro repetido

Use o agrupamento exato dos quatro divisores da etapa 108. Escreva v_r(t)=2e_r+epsilon_r, epsilon_r em {0,1}; v_r(a)=e_r. Cada grupo é identificado por um divisor U com expoentes pares em p,q. A contribuição de um grupo é lambda(U) tau(log(U/V)), UV=t/(pq), onde tau(x)=max(0,min(2 log p, log(pq)-|x|)). O número EXATO de grupos é

    G(t)=(e_p+1)(e_q+1) prod_{r != p,q}(2e_r+epsilon_r+1)
        <= tau_div(a²) 2^(omega(B)-2).

De fato e_p+1<=2e_p+1, idem q, e 2e_r+2<=2(2e_r+1) nos demais primos de B; para r fora de B o fator é exato. Isso não exige que a seja coprimo de B. Consequentemente

    |A(t)| <= 2^(omega(B)-1) tau_div(a²) log p.                (4)

A multiplicidade dos fatores repetidos é agora absorvida pelo peso somável

    sum_{a>=1} tau_div(a²)/a² = zeta(2)^3/zeta(4) < infinito.   (5)

A identidade vem dos fatores locais sum_{j>=0}(2j+1)x^j=(1+x)/(1-x)^2, x=r^-2.

## 3. Região mista: um crivo unidimensional independente

Fixe beta em (0,1/4], Y=N^beta, 2<=Z<=Y. Seja T_mix a soma W_n(t)|A(t)| sobre t de paridade par, p<=Z, q>Y, e (t,Q)=1. Provamos uniformemente em Z,n,Q (inclusive Q móvel nesta seção)

    T_mix/H <= C 2^(3/beta)/beta * log Z/log N + o_beta(1),    (6)

com C absoluto. A cauda a>N^eps, eps=10^-5, custa o(H): até a<=N^(2/3), conte H/a²+1; acima fixe m=t/a²<=O(N^(2/3)) e conte no máximo um a no intervalo (n/sqrt(m),(n+1)/sqrt(m)). O número de representações é O(N^(1-eps)+N^(2/3)), multiplicado pela cota uniforme |A(t)|<=tau_div(t) log t=N^o(1). Cada t tem apenas um núcleo físico.

Nos demais escreva B=pv, com v livre de quadrados, P^-(v)>Y e v>1. Para N grande t<=N³, logo omega(B)-1=omega(v)<=3/beta. Por (4), retire paridade, liberdade de quadrados, v>1 e coprimalidades SOMENTE no majorante positivo, e obtenha

    T_mix <= 2^(3/beta) sum_{a<=N^eps} tau_div(a²)
            sum_{p<=Z} log p sum_{v:P^-(v)>Y} W_n(a²pv) + o(H).

Convenção P^-(1)=infinito. A relação entre a e B continua permitida, sem restrição espúria.

Crivo unidimensional, D=floor Y: para qualquer intervalo J de comprimento h dentro da janela, o número de v com a²pv em J, P^-(v)>Y, é <= h/(a²p G(D))+D², com G(D)=sum_{e<=D}mu²(e)/phi(e)=log D+O(1). Revisão da etapa 84: pesos xi_e quadrado-livres com suporte e<=D, xi_1=1, |xi_e|<=1, fornecem majorante (sum_{e|v}xi_e)^2. A forma sum xi_e xi_f/[e,f] diagonaliza como sum_r phi(r)y_r², y_r=sum_{r|e}xi_e/e. Escolher y_r=mu(r)/(phi(r)G(D)) e inverter dá xi_1=1 e a forma 1/G(D). A fórmula invertida é xi_e=mu(e)e/(phi(e)G(D)) sum_{k<=D/e,(k,e)=1}mu²(k)/phi(k); |xi_e|<=1 incluindo em G os produtos kf, f|e. Contar múltiplos em intervalo tem erro <=1 por par de pesos, portanto <=D². Para G, a convolução de mu²(e)/phi(e) com a inversa de 1/e tem fatores locais 1+r^(-s)/(r(r-1))-r^(-2s)/(r(r-1)), de valor 1 em s=0 e soma absoluta dos coeficientes ponderada por 1+log e finita. Somar a função harmônica dá log D+O(1).

Integre superníveis de W (intervalos; integral dos comprimentos H, altura 15/8). A soma em v é <=H/(a²p G(D))+O(D²). Use (5) no principal e sum_{p<=Z} log p/p=log Z+O(1), Selberg 1949 eq.(1.4). O resto, para beta fixa, é O_beta(N^(eps+3beta+o(1)))=o(H), pois sum_{a<=N^eps} tau_div(a²)<=N^(eps+o(1)), há <=Y primos p e D²<=Y². Isso demonstra (6). O erro o_beta é uniforme em Z e Q; não se exige uniformidade quando beta->0 antes do limite em N.

## 4. Retirar a segunda âncora

Por 108, para 0<beta<=c0 fixo, a soma dos módulos POR PAR p<q<=N^beta tem limsup normalizado <=C0 exp(-b0/beta), com constantes absolutas c0,C0,b0>0. Não substituímos esta cota pela soma dos módulos por inteiro. Para q>Y aplique (6) e a desigualdade triangular dentro de cada par. Então, para Z<=N^beta,

    limsup sup_n (sum_{p<=Z,q>p}|E_{p,q;Q}|/H)
        <= C0 exp(-b0/beta)
            + C 2^(3/beta)/beta * limsup(log Z/log N).

Se Z=N^o(1), para cada beta fixa a segunda parcela é zero; deixe beta->0 DEPOIS do limsup. Isso prova (1). Para Z=N^delta, escolha beta=6 log 2/log(1/delta), com delta suficientemente pequena para delta<=beta<=min(c0,1/4). A segunda parcela é O(delta^(1/2) log(1/delta))=O(delta^(1/3)), e a primeira é C0 delta^(b0/(6 log 2)). Logo (2) com kappa=min(1/3,b0/(6 log 2)). Não se extrai valor efetivo das constantes herdadas. Esta é uma conclusão mais ampla que 108, embora o expoente possa ser muito pequeno.

## 5. Setor de núcleo semiprimo: cota independente com constante explícita

Primeiro uma classificação de sinal exata, também com fatores repetidos. Se t na janela tem lambda(t)=+1 e um primo l>n, então l>=n+1 e t=l m com m<=n, l não divide m. Todos os divisores curtos são exatamente os divisores de m, e lambda(m)=-1. Portanto sum_{d|m}lambda(d)=0 e

    A(t)=-2 sum_{d|m}lambda(d)log d
        =2 (lambda*log)(m)
        =2 sum_{b²|m} Lambda(m/b²).

A última identidade é da etapa 35 (ou segue das séries de Dirichlet absolutely convergent para Re s>1). Se o núcleo de m tem mais de um primo, A(t)=0. Se t=a²pq, q=l, p<q, A(t)=2(v_p(a)+1)log p, estritamente positivo; a fórmula inclui p|a. Não se presume que A(t)>=0 quando o maior primo é curto.

Fixe delta em (0,1), eps>0 com 2eps+delta<1. Na soma de (3), a>N^eps custa o(H) pelo argumento da seção 3. Para a<=N^eps e p<=N^delta, a²p<=N^(2eps+delta)<n, logo q=t/(a²p)>n; a classificação acima se aplica e q não divide a. Os primos p e a devem ser coprimos com Q. Particione a janela em M partes iguais, M fixo, e use Brun–Titchmarsh de Montgomery–Vaughan (1973), Teorema 2, módulo 1, no intervalo de q de comprimento y=H/(M a²p)>1 uniformemente. A contagem é <=2y/log y. Majorar W pela soma de Darboux superior D_M(w) dá, para cada a,p,

    sum_{q primo} W_n(a²pq) |A(a²pq)|
        <= 4 H D_M(w) (v_p(a)+1) log p/(a²p log(H/(M a²p)))

na região física; retirar condições em q apenas aumenta o majorante positivo. Use log(H/(M a²p)) >= (1-2eps-u)log N+O_M(1), u=log p/log N, e a série convergente exata, para p que não divide Q,

    sum_{(a,Q)=1} (v_p(a)+1)/a² = C_Q/(1-p^-2).

O fator adicional (1-p^-2)^-1 pode ser substituído por 1 no limite, pois a diferença ponderada por log p/p tem soma absolutamente convergente; o denominador é >>log N. Por Mertens na forma sum_{p<=x}log p/p=log x+O(1), a medida (1/log N) sum log p/p delta_{log p/log N} converge em [0,delta] para du, inclusive na origem; excluir os finitos primos de Q não altera isso. Resulta

    limsup sup_n soma/H <= 4 C_Q D_M(w)
           integral_0^delta du/(1-2eps-u)
        = 4 C_Q D_M(w) log((1-2eps)/(1-2eps-delta)).

Primeiro M->infinito, depois eps->0; cada cauda é o(H) para eps fixo. Isso prova (3), uma cota absoluta para o setor inteiro definido, não apenas sua parte livre de quadrados. Por exemplo, delta=1/4 dá 4 C_Q log(4/3). Não se afirma constante ótima, assíntota ou controle de p até N. Esta demonstração não usa o lema recíproco da 105. Os quadrados próprios R_Q (núcleo de um primo na parcela ímpar) continuam uma soma diferente.

## 6. Fontes e execução

Fontes primárias reconferidas visualmente: A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals 50 (1949), p.305 eq.(1.4), https://davidoffner.wordpress.com/wp-content/uploads/2016/06/selberg-elempnt1949.pdf ; H. L. Montgomery e R. C. Vaughan, The large sieve, Mathematika 20 (1973), p.121, Teorema 2 (1.10), https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . O artigo de Selberg no ICM 1950 (crivo geral) não abriu nesta rodada; a forma quadrática necessária é derivada na seção 3. Não atribuímos a esses autores as novas deduções específicas.

O corpo de run do arquivo first_odd_anchor_test.js foi executado em V8, versão inicial sem a verificação adicional de primo longo e depois a versão publicada, cuja saída foi:

    {"limit":120000,"eligible":59611,"repeated":23086,"repeatedSemiprimes":19966,"overlap":7371,"groups":176672,"exactRatios":59611,"longSemiprimes":40619,"longZero":3995,"windows":60,"physical":7529,"relaxed":12863,"mixedRepeated":3297,"mixedSemiprimes":6979,"sieveDiagonals":19,"sieveIntervals":1824}

Testes exatos por razões BigInt de exp(A), agrupamento trapezoidal, cota em (4) e classificação de primo longo. Na região mista, os 60 casos são combinações de 5 janelas físicas e 12 cortes; o majorante de testemunhas é comparado em inteiros com o numerador do kernel e um peso positivo substituto de log p (a desigualdade real em log é verificada separadamente pelas razões BigInt). As 19 diagonais de Selberg e 1.824 intervalos de crivo são verificados com escala inteira comum, inclusive normalização, |xi_e|<=1, densidade 1/G(D) e resto D². A fatoração é por crivo de menor primo até 10^6. Não se simula a escala assintótica beta pequena, não se certifica RH, Legendre ou as estimativas herdadas; sem execução Lean, revisão independente ou reivindicação de originalidade.

## 7. Saldo

O setor remanescente após (1) tem todos os primos de expoente ímpar acima do corte subpolinomial escolhido; fatores de expoente par não foram excluídos. Após (2), podemos fixar uma potência pequena e pagar erro controlado para retirar toda primeira âncora pequena. É um ganho pontual efetivo, não uma nova formulação de E_Q. A cota (3) oferece também orçamento independente para os núcleos semiprimos com p pequeno. O problema central agora está no setor de núcleo rugoso com p,q polinomiais grandes; não controlamos todos os semiprimos equilibrados ou E_Q/H<2. Não houve melhoria de R_Q, limiar efetivo, certificação Lean ou prova de Legendre/RH. Apenas branch de pesquisa; sem merge, force, PR upstream, build remoto solicitado ou despesa externa.
