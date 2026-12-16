# Etapa 182 — Soma centrada sem suavização abaixo da escala da raiz

16/12/2026. HEAD inicial f53e9c087dd21efefa4a3f7cb39c963af06febe9 (181); main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Base cab7e815b196141927deb0db14c96c5bd9d8a7af confirmada ancestral (184 à frente, zero atrás). Relidas 34,35,63,105,124,132,157,180,181; guia 0.0.7 consultado. Mudança: auditar e fortalecer o núcleo da pesquisa para um artigo de resultados parciais, sem continuar apenas a otimização de constantes de setores. Não reivindicamos prioridade científica.

## 1. Enunciado

Seja X real tendendo a infinito, n=sqrt(X) (não necessariamente inteiro), Q inteiro positivo FIXO, C>0 fixo, 0<=h<=Cn. Defina, para inteiros t,

    A(t)=sum_{d|t, d²<t} lambda(d) log(t/d²),
    A0(t)=sum_{d|t, d²<t} lambda(d),
    C_Q=zeta(2) prod_{p|Q}(1-p^-2).

As somas T_A e T_0 são sobre X<t<=X+h, (t,Q)=1, sem suavização. Para todo M>0, uniformemente em X e h nessa faixa, demonstramos em texto, sem RH,

    T_A=2 C_Q h+O_{Q,C,M}(h/log^M X+X^(97/200)),
    T_0=O_{Q,C,M}(h/log^M X+X^(97/200)).                   (1)

Em particular para X^(49/100)<=h<=C sqrt(X), o erro relativo é O(log^-M X+X^(-1/200)), e a assíntota vale em TODAS as janelas, não quase todas. A etapa 63 tratava o kernel suave entre quadrados consecutivos. Aqui a escala é estritamente menor por uma potência de X, sem suavização nem restrição de extremidade quadrada. Não se trata de uma assíntota de Lambda, nem de uma afirmação sobre primos em todos esses intervalos.

## 2. Auditoria e expansão polinomial do lema da etapa 63

Fixe delta=1/30, U=floor(n^(1/10)), L=floor(n^(2/25)). Para c<=|beta|<=C' n^delta, c,C'>0 fixos, n^(1-delta)/2<=D<=n, e qualquer subintervalo J de [D,2D] interseção [1,n], vale

    sum_{d in J} lambda_Q(d) exp(2pi i beta n²/d) <<_{Q,c,C'} n^(1-delta). (2)

Prova autônoma dos expoentes (não se extrapola o lema logarítmico da 63). Escreva lambda_Q(d)=lambda(d)1_(d,Q)=1, lambda_Q=lambda*1_{b|rad Q}, lambda=mu*1_square. Ambas são identidades verificáveis em potências de primos. Para cada b|rad Q, separar a>n^delta na convolução d=b a² m custa O_Q(n^(1-delta)+sqrt n), pela contagem sum(n/(b a²)+1) até sqrt(n/b). Resta m~Y=D/(b a²), Y>>_Q n^(1-3delta)=n^.9.

Vaughan exata: mu=2 mu_s-mu_s*mu_s*1+mu_l*mu_l*1, mu_s=mu1_{<=U}, mu_l=mu1_{>U}, por mu*1=delta_1. O primeiro termo é ausente nesta faixa. Tipo I, m=st r, s,t<=U: segunda derivada da fase beta n²/(b a² st r), em r~D/(b a² st), dá

    |sum_r e(f(r))| << sqrt(|beta|) n/sqrt D
                       + D^(3/2)/(sqrt(|beta|) n b a² st)
                    << n^(.5+delta).

Somar a<=n^delta e s,t<=U custa O(n^(.7+2delta))=O(n^(23/30)), abaixo de n^(29/30).

Tipo II: mu_l(u)(mu_l*1)(v); ambos u,v>U e coeficientes O_epsilon(n^epsilon), epsilon=1/1000. Divida em caixas diádicas com tamanhos P<=R, PR~Y. Então R>>n^(9/20), P>>U, e o bloco de tamanho P pode ser repartido em blocos de comprimento <=L. Cauchy-Schwarz no índice r~R e expansão do quadrado retiram o coeficiente longo. Para p,q distintos no mesmo bloco, Delta=|p-q|<=L, a fase beta n²(1/p-1/q)/(b a² r) tem segunda derivada de módulo comparável a F Delta/R, F=|beta|b a² n²/D². Temos F>>1 e F<<n^(5delta)=n^(1/6). O teste de segunda derivada, em qualquer subintervalo (os cortes de produto se intersectam em intervalos), dá

    |corr(p,q)|/R << sqrt(F L/R)+1/sqrt(F R).

Diagonal O(LR); Cauchy-Schwarz dá por bloco O(L R n^(2epsilon) [1/L+sqrt(F L/R)+1/sqrt(F R)]^(1/2)). Mesmo para último bloco incompleto, somar O(P/L) blocos é válido pois P>>L. Como os expoentes das três parcelas são -2/25, -61/600, -9/40, respectivamente, a economia após raiz e coeficientes é 1/25-2/1000=19/500. O custo da caixa é O(PR n^(-19/500)); somando caixas log² n e a com sum_a 1/a²=O(1), sobra potência estritamente maior que delta. Assim a cauda de quadrados domina a cota (2). Não usamos hipótese sobre zeros não triviais. O argumento reproduz e verifica o sinal da identidade e as correlações da 63 com novos parâmetros.

## 3. Discrepância assinada e corte físico

Para e|rad Q e T=X ou X+h, a parte fracionária {T/(ed)} usa fases beta=k T/(e X), 1<=k<=K=floor(n^delta), logo (2) aplica-se. Em n^(1-delta)<d<=n, por blocos diádicos, os somatórios assinados sobre qualquer prefixo são O_Q(n^(1-delta)log n). Os somatórios sem sinal mas com (d,Q)=1 têm cota O_Q(n^(.5+delta)log n) por inclusão-exclusão finita e o mesmo teste de segunda derivada; aqui basta substituir d por um múltiplo de cada divisor fixo de Q.

Aplique Erdős–Turán separadamente aos subconjuntos lambda_Q(d)=+1 e -1, cujos indicadores são (1_(d,Q)=1 +/- lambda_Q(d))/2. Em cada prefixo da faixa longa, a discrepância não normalizada é O_Q(n^(1-delta)log² n), pelo termo n/K e a soma harmônica sobre k. Integrar a discrepância em superníveis da parte fracionária controla a diferença frente a 1/2 com essa mesma cota; a convenção semiaberta e a integração não exigem evitar fases inteiras. Subtrair T=X e T=X+h cancela as meias unidades. Para peso log(X/d²) use soma parcial (supremo e variação O(log n)). Na faixa curta d<=n^(1-delta), estimar cada diferença de partes fracionárias por 1 custa O(n^(1-delta)log n). Logo erro dos pisos, com peso 1 ou log(X/d²), O_Q(n^(1-delta)log³ n)=O_Q(n^.97).

Justifique a congelação do corte: d<=n garante d²<=X<t; os divisores móveis adicionais n<d<sqrt(X+h) estão numa banda de O_C(1) inteiros, e cada admite O_C(1) múltiplos na janela, pois h/d=O_C(1). Assim o custo em A0 é O_C(1), e no logaritmo O_C(1/n). Para os divisores congelados, trocar log(t/d²) por log(X/d²) custa no máximo (h/X) sum_{d<=n}(h/d+1)=O_C(log n), sem sinal. As fórmulas de pisos com (m,Q)=1 são exatas:

    sum_{e|rad Q} mu(e) [floor((X+h)/(ed))-floor(X/(ed))].

O termo linear é h rho_Q/d, rho_Q=phi(Q)/Q. Resulta T_0=h rho_Q sum_{d<=n}lambda_Q(d)/d+O_Q,C(n^.97), e T_A=h rho_Q sum_{d<=n}lambda_Q(d)log(X/d²)/d+O_Q,C(n^.97).

## 4. Modo zero e consequência para E_Q

A cota clássica de Mertens mu, convoluída com quadrados e os divisores de rad Q (Q fixo), dá sum_{d<=y}lambda_Q(d)<<_Q y exp(-c_Q sqrt(log y)); separar a<=y^1/4 e a>y^1/4 justifica a convolução como na 34. Por soma parcial as caudas de sum lambda_Q(d)/d e sum lambda_Q(d)log d/d são O_{Q,M}(log^-M n) para todo M. A série F_Q(s)=zeta(2s)/zeta(s) prod_{p|Q}(1+p^-s) tem F_Q(1)=0, F'_Q(1)=zeta(2)prod_{p|Q}(1+1/p). Como log X=2log n, o fator rho_Q F'_Q(1)=C_Q e as caudas absorvem a potência de log. Isto prova (1).

Para reutilizar a decomposição da 35, exclua os O_C(1) quadrados na janela; seu peso absoluto O(tau(t)log t)=n^o(1) não afeta (1). Em não quadrados o pareamento usa d<sqrt(t), e dá exatamente E_Q+S_Q+R_Q=T_A sobre não quadrados, com S_Q=sum Lambda(t) e R_Q=sum_{a>=2,a²m=t} Lambda(m), mantendo a restrição coprima. Se h>=X^.49=n^.98, obtemos um orçamento explícito para R_Q sem Iwaniec: para a<=T=floor(log^4 n), Brun-Titchmarsh módulo 1 dá soma sobre m primo <=[200/49+o(1)] h/a², pois log(h/a²)>=(.98-o(1))log n e log m<=2log n+O(1). Potências próprias de m: O_C(T log² n), por contar bases num intervalo de comprimento O_C(1) para cada expoente. Para T<a<=n^(2/3), conte múltiplos por h/a²+1; acima fixe m=O(n^(2/3)) e conte a em banda de comprimento O_C(1). Ponderando por log(X+h), as caudas são O_C((h/T+n^(2/3))log n)=o(h). Portanto

    R_Q/h <= (200/49+o(1))(C_Q-1)+o(1).

Se não houver primo, S_Q=o(h), pois a janela contém O_C(1) bases para cada expoente >=2 e O(log n) expoentes; o peso é O(log n). Logo uma lacuna nessa escala exige E_Q/h >= 2 C_Q-(200/49)(C_Q-1)-o(1). Na escala original a 146 tem a constante melhor 36/11; aqui apenas estendemos o domínio, sem alegar melhora na constante. Nenhuma cota superior nova para E_Q global é provada. O módulo móvel também não decorre de (1).

## 5. Fontes, testes e prioridade

Green–Tao, Quadratic uniformity of the Möbius function, Ann. Inst. Fourier 58 (2008), pp. 1864 e 1876 (Exemplo 1, Lema 4.1), https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf ; Graham–Kolesnik, Van der Corput's Method of Exponential Sums, Teorema 2.2 p.8, https://beckassets.blob.core.windows.net/product/readingsample/666252/9780521339278_excerpt_001.pdf ; páginas conferidas visualmente nesta rodada. Erdős–Turán, On a problem in the theory of uniform distribution I (1948), Teorema III p.374, https://users.renyi.hu/~p_erdos/1948-02.pdf (texto recuperado). Montgomery–Vaughan, The large sieve (1973), Teorema 2, DOI 10.1112/S0025579300004708, enunciado também conferido nas notas https://ramare-olivier.github.io/TME-EMT/Latex/booklet.pdf#page=91; PDF primário não abriu integralmente nesta rodada.

Busca bibliográfica inicial encontrou a literatura de somas truncadas de Möbius/GPY e funções multiplicativas em quase todos os intervalos (Matomäki–Radziwiłł, Annals 2016, https://annals.math.princeton.edu/2016/183-3/p06). Não localizou nesta busca uma afirmação idêntica a (1); isso não estabelece prioridade. É necessário pesquisar também estimativas clássicas para problemas de divisores com coeficientes de Liouville e somas recíprocas. O núcleo usa ferramentas conhecidas, não reivindicamos um método inédito.

Código sharp_centered_subcritical_182.js, blob 0d91ba004d080e625a51bffbd7a94d3d372fb493. Corpo run executado duas vezes em V8 nesta rodada, saídas coincidentes:
{"parity":299453,"squares":546,"windows":1008,"floors":344862,"exactEndpoints":1954,"filter":77280,"freeze":1008,"budget":{"scale":3000,"typeI":2300,"typeIISaving":114,"target":2900,"final":2910}}
A identidade em não quadrados foi testada com pesos aditivos inteiros substituindo log p. Pisos e filtros exatos na faixa pequena, extremos em quartos de inteiros, comparados à enumeração direta. Congelação logarítmica em ponto flutuante com tolerância explícita, não certificação intervalar. Orçamento racional dos expoentes conferido em unidades 1/3000. Os testes não verificam a assíntota nem a distribuição de primos. Sem Lean, revisão externa, prioridade confirmada, limiar efetivo, demonstração de Legendre ou RH. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
