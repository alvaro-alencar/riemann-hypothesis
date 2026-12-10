# Etapa 36 — Eliminação pontual das duas paridades na faixa quase equilibrada

10/12/2026. Continuação de cab7e815b196141927deb0db14c96c5bd9d8a7af (Etapas 34–35). Demonstração em texto, incondicional. Não é uma prova de Legendre, RH ou uma alegação de originalidade. A novidade dentro do percurso é quantificar o argumento multiplicativo de Kátai em uma faixa que cresce com n, aplicando-o aos DOIS lados do dobramento, e não apenas à soma não torcida da Etapa 34. A cota obtida é lenta; não se infere dela controle suficiente da parcela restante.

## 1. Enunciado

Fixe Q inteiro positivo, independente de n, e o kernel físico w(v)=30v²(1-v)² em [0,1], zero fora. Escreva X=n², H=2n+1, b=(n+1)², W_n(l)=w((l-X)/H), L=log log n, B=L^(1/4), D=floor(n/B), M=floor(X/D), para n suficientemente grande (B>=3 e D>=1). Seja lambda_Q(r)=lambda(r)1_{(r,Q)=1}. Defina

    A_bal = sum_{D<d<=n,m>=1,(dm,Q)=1} lambda(d) W_n(dm) log(m/d),
    B_bal = sum_{D<d<=n,m>=1,(dm,Q)=1} lambda(m) W_n(dm) log(m/d).

**Proposição:** uniformemente em todos os inteiros n suficientemente grandes, com Q fixo,

    |A_bal|+|B_bal| <<_{Q,w} H (1+log L) L^(-1/4).

Em particular, as duas projeções de paridade da contribuição centrada da Etapa 35, nesta região, valem

    E_bal=(A_bal+B_bal)/2 = o(H),
    O_bal=(A_bal-B_bal)/2 = o(H).

Essas são somas assinadas. Não se afirma que a soma dos módulos das parcelas seja pequena. Não há hipótese de RH. A prova funciona com kernels suficientemente regulares para as três integrações por partes abaixo; mantemos o kernel anterior para não mudar o objeto estudado.

## 2. Geometria discreta: complementação exata do corte

Para X<dm<b, se d<=n então m>n; reciprocamente, se m>n então d<=n. Além disso, quando HD<=X, o conjunto de pares de inteiros positivos que satisfaz X<dm<b e D<d<=n coincide EXATAMENTE com o conjunto que satisfaz X<dm<b e n<m<=M, M=floor(X/D).

De fato, d>D implica d>=D+1, logo m<b/(D+1)<=X/D, sendo a última desigualdade equivalente a HD<=X. No sentido inverso, m<=X/D implica d>X/m>=D. A desigualdade m>n força d<=n, pois d,m>=n+1 seria incompatível com dm<b. Com B>=3 para n grande, D<=n/3 e HD<=X. Não existe erro de fronteira nem é necessária uma soma de pares próximos dos extremos. As condições de coprimalidade são preservadas.

Assim A_bal é uma soma exterior em d sobre [D+1,n] com multiplicativa lambda_Q(d), e B_bal é uma soma exterior em m sobre [n+1,M] com multiplicativa lambda_Q(m). No primeiro caso a parte logarítmica é log(l/d²), no segundo é log(m²/l), l=dm. Em ambos os casos o fator interno é livre, exceto pela coprimalidade com Q, e o mesmo peso físico W_n se aplica.

Como lambda(dm)lambda(d)=lambda(m), as projeções (A_bal±B_bal)/2 são exatamente as restrições de paridade par e ímpar. Isso vale inclusive com fatores repetidos. A identidade foi testada com pesos aditivos inteiros no lugar dos logaritmos.

## 3. Kátai quantitativo em blocos próximos de n

Referência à ferramenta clássica: V. Bergelson et al., A generalization of Kátai's orthogonality criterion with applications, DOI 10.3934/dcds.2019108, https://www.aimsciences.org/article/doi/10.3934/dcds.2019108 . O enunciado foi consultado nesta rodada. Usamos abaixo uma prova elementar com as dependências de parâmetros explícitas, não atribuímos a faixa quantitativa ao artigo. Para o teste de segunda derivada de van der Corput, ver também as Etapas 21, 30, 34.

Ponha P=floor(n^(1/16)), K=floor(L), S=sum_{p<=P}1/p, sobre primos. Mertens dá S~L. Seja f completamente multiplicativa de módulo <=1, R entre n/(2B) e 2nB, I qualquer intervalo contido em [R,2R], e beta real com 1/Q<=|beta|<=K (Q fixo). Denote a(r)=1_I(r)e(beta X/r), e(t)=exp(2 pi i t). Então

    |sum_r f(r)a(r)| <<_Q R/sqrt(L)

uniformemente nessas escolhas, para n grande.

Prova. Tome omega_P(r)=sum_{p<=P}1_{p|r}. Pela contagem de múltiplos até 2R,

    sum_{r<=2R}(omega_P(r)-S)^2 <= 2R S+O(P²+PS).

De fato, expandir o quadrado, usar floor(2R/p) e floor(2R/(pq)) e comparar com os termos principais, cuja variância é 2R sum_p(1/p-1/p²). A imprecisão de 2R não inteiro é absorvida pelo mesmo erro. Cauchy–Schwarz e multiplicatividade completa dão

    S sum_r f(r)a(r)
       = sum_m f(m) sum_{p<=P} f(p) a(pm)
          + O(R sqrt(S)+sqrt(R) P),

pois S<=P e a é suportada até 2R. Use Cauchy–Schwarz em m (m<=2R), e expanda o quadrado da soma sobre primos. O diagonal custa O(R S): para cada p há O(R/p) inteiros m, já que R/P->infinito.

Para p!=q, o suporte comum de a(pm),a(qm) exige p/q entre 1/2 e 2, e m~R/p. A fase de correlação é beta X(1/p-1/q)/m. Sua segunda derivada é comparável em módulo a

    |beta| n² |p-q| p/R³,

com sinal constante. O teste de segunda derivada em um intervalo (inclusive intervalo parcial) fornece

    |sum_m a(pm) conj(a(qm))|
       << n sqrt(|beta| |p-q|/(Rp))
          + R^(3/2)/(n sqrt(|beta| |p-q|p))
       <<_Q n^(1/2) (sqrt(K B)+B^(3/2)).

As correlações com suporte vazio são zero. Há no máximo P² pares, de modo que a soma dos módulos fora do diagonal é O_Q(n^(5/8) (sqrt(KB)+B^(3/2)))=o(R S), uniformemente, pois B,K são potências fixas de log log n. A aplicação de Cauchy–Schwarz em m limita a soma principal por O_Q(R sqrt(S)). Também sqrt(R)P=o(R sqrt(S)). Divida por S e use S~L. Isso demonstra a cota, inclusive para todos os subintervalos I. Por soma parcial ela vale com uma amplitude de supremo e variação total limitados por A, multiplicando o lado direito por O(A).

A dependência crucial é R/sqrt(L), não o(n) sem uniformidade. A faixa de parâmetros escolhida não permite tomar B=n^c, c>0 fixo; não se obteve ganho de potência em n.

## 4. Poisson e amplitudes dos dois lados

Após inclusão-exclusão na variável interna coprima com Q, cada soma tem termos, para e|Q, de forma

    sum_{r em I} lambda_Q(r) (H/(re))
       sum_{h inteiro} e(-hX/(re)) ghat_{n,r}(hH/(re)),

multiplicados por mu(e). Aqui I é (D,n] ou (n,M], g_{n,r}(v)=±w(v)log((X+Hv)/r²), v em [0,1], e ghat é a transformada de Fourier com e(-tv). O sinal + corresponde a A_bal, o sinal - a B_bal. A fórmula de Poisson e a convergência absoluta são justificadas como na Etapa 34. Para r~R escreva L_R=1+|log(R/n)|.

As funções g, r∂_r g e v g têm derivadas em v até terceira ordem, limitadas por O_w(L_R) no interior de [0,1]. As funções e suas primeiras derivadas anulam-se nas fronteiras; as segundas derivadas têm limites finitos ali. Três integrações por partes, incluindo os possíveis termos de fronteira de ordem três, dão

    |ghat(t)|+|r∂_r ghat(t)|+|∂_t ghat(t)|
        <<_w L_R (1+|t|)^(-3).

O limite para ∂_t ghat resulta da transformada de -2 pi i v g. A derivação em r pode ser feita sob a integral em [0,1]. É por isso que se fixou o kernel polinomial, em vez de pressupor uma derivada terceira para todo kernel da Etapa 34.

Para o modo h, no bloco r~R, a amplitude a_h(r)=(H/(re)) ghat_{n,r}(hH/(re)) satisfaz

    sup |a_h| + integral |a_h'(r)| dr
       <<_{Q,w} (n/R) L_R (1+|h| n/R)^(-2).

De fato, r∂_r a_h é combinação da própria amplitude, de r∂_r ghat e de t∂_t ghat, com t=hH/(re); a cota anterior perde no máximo uma potência do decaimento. A integração de dr/r em um bloco diádico custa O(1). Valem as mesmas cotas em blocos parciais.

## 5. Orçamento dos modos

O modo h=0 para e|Q, somando e com mu(e), é

    ±rho_Q sum_{r em I} lambda_Q(r)/r [J_n-2H log r],

com J_n=integral W_n(l)log l dl, rho_Q=phi(Q)/Q. Pela estimativa incondicional da Etapa 34 para as somas acumuladas de lambda_Q, e soma parcial, o módulo é O_{A,Q,w}(H (log n)^(-A)) para qualquer A fixo: em ambas as faixas r>=n/(2B), o termo entre colchetes dividido por H é O(1+log B), sua variação logarítmica é O(1+log B), e as caudas de lambda_Q(r)/r e lambda_Q(r)log r/r decaem mais rapidamente que toda potência inversa de log n. Isso não usa a anulação da soma integral em t como hipótese.

Para 0<|h|<=K, aplique a seção 3 com f=lambda_Q e beta=-h/e. Em um bloco r~R, o módulo da soma dos modos é

    <<_{Q,w} (R/sqrt L) * (n/R) L_R
                  sum_{h!=0}(1+|h| n/R)^(-2)
     <<_{Q,w} (R/sqrt L) L_R min(R/n,1).

A última soma é O((R/n)^2) para R<=n (pela série de h^-2) e O(R/n) para R>=n (comparação com a integral). Somar os blocos R<=n custa O(n/sqrt L), pois a soma geométrica de R²/n vezes 1+log(n/R) é O(n). Para n<=R<=2nB, custa O(nB(1+log B)/sqrt L). As constantes não dependem do número de modos.

Para |h|>K, basta a cota de Fourier de duas integrações por partes. Mesmo somando módulos, o resto por r é O_{Q,w}((r/n)(1+|log(r/n)|)/K), e o total nas duas faixas é

    O_{Q,w}(n B² (1+log B)/K).

Com B=L^(1/4), K=floor L, as duas parcelas de erro são O(H (1+log L) L^(-1/4)) e O(H (1+log L) L^(-1/2)), respectivamente. Isso prova a proposição da seção 1. Todos os erros são incondicionais. A potência de log log não tem pretensão de ser ótima.

## 6. Consequência para a dificuldade restante

Sejam A_Q(n), E_Q(n), S_Q(n), R_Q(n), C_Q as quantidades das Etapas 34–35. Defina B_Q(n)=sum_{(l,Q)=1} W_n(l) lambda(l) A(l), e A_short,B_short as duas somas de A_Q,B_Q restringindo d<=D.

Por dobramento e pela presente proposição,

    A_short = 2 C_Q H + o(H),
    B_short = B_Q+o(H),
    S_Q+R_Q = (A_short-B_short)/2+o(H),
    E_Q = (A_short+B_short)/2+o(H).

De modo explícito, B_short=sum_{d<=D,m>=1,(dm,Q)=1} lambda(m) W_n(dm) log(m/d). Já não há uma parte quase equilibrada a estimar nessa soma. O fator de Liouville recai sobre o cofator maior m; o comprimento das somas internas m é H/d, que para d próximo de D é da ordem B. Não se dispõe de um controle pontual suficiente desses sinais nessa faixa. Uma eventual janela sem primo implica, pela Etapa 35,

    B_short/H >= 8-6 C_Q-o(1).

Para Q=210, C_Q=1.0312729495..., o limiar é aproximadamente 1.812362303. Isso não é uma melhora da margem de positividade da Etapa 35: é a sua tradução para a soma torcida curta, depois de demonstrar o desaparecimento das duas paridades na faixa quase equilibrada. Nenhuma cota superior abaixo desse limiar foi demonstrada. Não é lícito usar os limites de segundo momento das Etapas 31–33 como estimativas pontuais, nem aplicar a cota de Kátai em somas internas de comprimento H/d sem verificar seus próprios parâmetros.

O próximo problema concreto é obter uma cota superior da soma B_short, explorando a convolução lambda*log ou informação aritmética adicional para os cofatores longos. A mera troca de posição das duas variáveis, sem controle de erro na região m>>nB, não resolve a questão. A comparação com resultados de Liouville/Möbius em TODOS os intervalos curtos permanece necessária; Matomäki–Teräväinen (JEMS 2023), DOI 10.4171/JEMS/1205, trabalha em escalas de expoente >0.55 para Möbius, não na faixa interna crítica deste argumento.

## 7. Testes realmente executados nesta rodada

    python research/esmeralda/balanced_parity_test.py --test
    python research/esmeralda/balanced_parity_test.py

Execução local: 5/5 testes aprovados, em 0.081 s. Verificadas a identidade exata de complementação do corte para D inteiros, o dobramento torcido com pesos aditivos inteiros, as projeções de paridade com frações exatas, a fórmula de variância de Kátai e as comparações de expoentes. Os testes não certificam as estimativas de somas exponenciais, Poisson ou a assíntota. O hash Git local do código efetivamente executado é c9478a05cd3483c2a45b888a0bead84dbbe868b6.

Diagnóstico com Q=210, kernel w e corte ILUSTRATIVO D=floor(n/4). O B=L^(1/4) assintótico cresce extremamente lentamente e os n calculados não representam o regime B>=3 com B tendendo a infinito. Portanto utilizamos o corte fixo 1/4 e não os parâmetros de taxa, explicitamente. Fatoração segmentada, sem crivo integral até o maior extremo 65537²=4.295.098.369. Os pesos logarítmicos são flutuantes, não certificados.

| n | A_Q/H | B_Q/H | A_bal/H | B_bal/H | A_short/H | B_short/H | E_bal/H | O_bal/H |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|128|1.72136886|-0.150111843|-0.119725801|-0.0574075735|1.84109466|-0.092704269|-0.088566687|-0.0311591135|
|512|1.86087482|-0.135173621|-0.0621059565|-0.00982998735|1.92298078|-0.125343634|-0.035967972|-0.0261379846|
|2048|2.00563831|-0.0242058231|-0.0212597843|-0.0172404378|2.0268981|-0.00696538529|-0.019250111|-0.00200967324|
|8192|2.0306495|0.0908807103|-0.0138372609|-0.0126066714|2.04448676|0.103487382|-0.0132219662|-0.000615294788|
|32768|2.04380688|-0.00835019593|-0.00840938721|-0.00523928545|2.05221627|-0.00311091048|-0.00682433633|-0.00158505088|
|65536|2.04904168|0.0116185857|-0.00477552489|0.000724807567|2.05381721|0.0108937781|-0.00202535866|-0.00275016623|

Main e prova upstream preservadas; nenhum PR, merge, build remoto ou gasto externo iniciado. Nenhuma formalização Lean ou revisão independente nesta rodada. Não há avaliação exaustiva de originalidade. Legendre permanece em aberto.
