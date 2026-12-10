# Etapa 31 — Liouville e a barreira quantitativa de paridade nas janelas de quadrados

10/12/2026. Continuação da Etapa 30, commit 6407ea34184637d74edbbc8f4b7b843a10b6dc9b. Demonstrações em texto. A estimativa espectral e a indistinguibilidade de Tipo I abaixo pressupõem RH. Não é prova de Legendre, verificação independente de RH ou reivindicação de prioridade. O modelo de paridade 1±lambda é clássico de Selberg; o objetivo desta rodada é localizá-lo quantitativamente nas janelas específicas do projeto.

## 1. Identidades e referência de entrada

Seja lambda(l)=(-1)^Omega(l), em que Omega conta fatores primos com multiplicidade. A multiplicatividade completa implica

    sum_{l>=1} lambda(l) l^(-s) = zeta(2s)/zeta(s) = F(s), Re(s)>1.
    lambda * 1 = 1_square,
    lambda * log = 1_square * Lambda.

As duas últimas são convoluções de Dirichlet: verificar a primeira em potências de primos, e multiplicar pela identidade log=1*Lambda para a segunda. Na janela aberta entre quadrados o primeiro somatório divisor é zero em todo inteiro; isso não implica que lambda seja pequena nessa janela. Na segunda identidade o termo d=1 da soma de quadrados dá Lambda(l), e os termos de quadrados d²|l, d>1, precisam ser tratados separadamente. Em l livre de quadrados lambda=mu, de modo que trocar mu por lambda nesse domínio não fornece uma nova estimativa de Vaughan.

A ferramenta de entrada sob RH é a estimativa clássica de Littlewood: para sigma0>1/2 e eta>0 fixos, 1/zeta(sigma+it)<<_{sigma0,eta}(1+|t|)^eta, uniformemente em sigma>=sigma0. Referência conferida visualmente: Titchmarsh, The Theory of the Riemann Zeta-function, segunda edição (Heath-Brown), p.337, (14.2.6), https://sites.math.rutgers.edu/~zeilberg/EM18/TitchmarshZeta.pdf (página PDF 172, índice zero). Como zeta(2sigma+2it) é limitada pela série absolutamente convergente para sigma>=sigma0, F tem o mesmo crescimento. F é holomorfa em Re(s)>1/2 sob RH, inclusive em s=1, onde o recíproco da zeta se anula. Não se assume simplicidade de zeros nem estimativa de 1/zeta'(rho).

A barreira clássica de Selberg com pesos 1+lambda em intervalos cumulativos e grande nível de distribuição é descrita por K. Ford, Asymptotic sieve methods, introdução, https://www.ford126.web.illinois.edu/wwwpapers/asymsieve.pdf . O resultado de Matomäki e Radziwill, Multiplicative functions in short intervals, Annals of Mathematics 183 (2016), 1015–1056, https://annals.math.princeton.edu/2016/183-3/p06 , fornece cancelamento em quase todos os intervalos curtos incondicionalmente. Não afirmamos superar sua generalidade ou os melhores resultados condicionais da literatura. A presente prova usa uma hipótese mais forte (RH) para obter um orçamento simultâneo explícito em janelas de quadrados, com pesos suaves.

## 2. Proposição: segundo momento uniforme em divisores

Fixe um kernel físico w não negativo, normalizado por integral_0^1 w=1, C² por partes, com w,w' nulos nas fronteiras e derivadas até ordem dois limitadas no interior. Tome, por exemplo, w(u)=30u²(1-u)² em [0,1], zero fora. Ponha H_n=2n+1, W_n(x)=w((x-n²)/H_n), e

    L_d(n)=sum_{d|l} lambda(l) W_n(l).

Sob RH, para todo epsilon>0,

    sum_{N<=n<2N}|L_d(n)|² <<_{epsilon,w} N^(2+epsilon)/d

uniformemente em todos os inteiros d>=1. Se d é maior que todas as janelas, a soma simplesmente se anula.

Prova. Pela multiplicatividade completa, L_d(n)=lambda(d) sum_m lambda(m) W_n(dm). Para eta>0 pequeno fixo, sigma=1/2+eta, a inversão de Mellin fornece

    L_d(n)/lambda(d) = 1/(2pi) integral_R F(sigma+it)
                      [integral_R g_{n,d}(v) exp(it v) dv] dt,
    g_{n,d}(v)=exp(sigma v) W_n(d exp(v)).

Comece em Re(s)=2, com série absolutamente convergente, e desloque até sigma. A transformada do peso é O_{n,d,w}((1+|t|)^-2) em toda a faixa, por duas integrações por partes; o crescimento subpotência de F e sua holomorfia justificam o deslocamento e a convergência absoluta. Não cruzamos a reta crítica. Para d fixo as funções g têm suportes em J_{n,d}=[2log n-log d,2log(n+1)-log d], de interiores disjuntos. A identidade g_{n,d}(v)=d^-sigma g_{n,1}(v+log d) dá, uniformemente em n no bloco,

    ||g_{n,d}||²_2 << d^(-2sigma) N^(4sigma-1),
    ||g''_{n,d}||²_2 << d^(-2sigma) N^(4sigma+3).

De fato, a largura logarítmica é O(1/N), e uma derivação no argumento do kernel custa O(N). As condições de fronteira eliminam termos de integração por partes.

Para a parte baixa |t|<=N, seja G(v)=(1/(2pi)) integral_{|t|<=N} F(sigma+it) exp(itv)dt. Por Plancherel e a cota da seção 1,

    integral_R |G|² << N^(1+2eta).

A contribuição de cada n é integral_{J_{n,d}} g G. Cauchy-Schwarz dentro de cada intervalo, seguido da soma sobre os suportes disjuntos, limita o quadrado da norma l² em n por

    << d^(-2sigma) N^(4sigma+2eta).

Para um bloco T<|t|<=2T, T=2^k N, k>=0, use duas integrações por partes dentro da transformada de g. O novo multiplicador é F(sigma+it)/(it)² (o sinal da segunda integração é positivo). Sua transformada inversa tem norma L² ao quadrado << T^(-3+2eta) por Plancherel. Repetir Cauchy-Schwarz e somar suportes dá

    ||L_d^(T)||_l²² << d^(-2sigma) N^(4sigma+3) T^(-3+2eta).

A soma geométrica das normas, para eta<1, é O(d^-sigma N^(2sigma+eta)). Inclua a parte baixa e use a convergência absoluta por n para justificar a decomposição. Como 4sigma+2eta=2+6eta, escolha eta<=epsilon/6 (e eta<1/4). Como d^(-2sigma)<=1/d, obtemos a proposição.

## 3. Uma barreira de paridade localizada e com erro de potência

Fixe 0<delta<1 e D=floor(N^(1-delta)). Considere os dois modelos de pesos não negativos a_±(l)=1±lambda(l), assumindo os valores 0 e 2. Defina as massas divisor-ponderadas em cada janela

    A_d^±(n)=sum_{d|l} W_n(l) a_±(l).

**Teorema condicional:** sob RH, para todo N suficientemente grande, com exceção de O_{delta,w}(N^(1-delta/4)) bases n em [N,2N), ambas as famílias satisfazem

    sum_{d<=D} |A_d^±(n)-H_n/d| <<_{delta,w} H_n N^(-delta/4).

As constantes são uniformes nas janelas não excepcionais; a excepcionalidade é comum aos dois sinais.

Prova. Escreva A_d^±=C_d±L_d, C_d=sum_m W_n(dm). Poisson (duas integrações por partes) dá C_d=H_n/d+O_w(d/H_n). A soma do erro geométrico até D é O_w(D²/N)=O_w(H_n N^(-2delta)). Para a parte assinada, a desigualdade triangular em l² e a proposição da seção 2 dão, para todo epsilon>0,

    ||sum_{d<=D}|L_d(n)||_l²(n)
       <= sum_{d<=D} ||L_d||_l²(n)
       << N^(1+epsilon/2) sum_{d<=D}d^-1/2
       << N^(1+epsilon/2) sqrt(D).

O quadrado é O(N^(2+epsilon)D). Com epsilon=delta/4, o número de janelas em que a soma excede N^(1-delta/4) é O(N^(1-delta/4)), por Markov/Chebyshev. Inclua o erro geométrico, menor que o limiar. Isso demonstra o resultado, inclusive d=1. Para qualquer potência fixa A, o erro relativo é o(log^(-A) N). Não é uma estimativa uniforme em todas as janelas, nem se toma delta variável.

O modelo a_+ possui peso zero em todo primo, e a_- peso dois. Assim, mesmo dados de Tipo I de altíssima precisão e nível D próximo da largura da janela não distinguem esses dois modelos em quase todas as janelas. Uma inferência de positividade de massa de primos que valesse para TODA sequência não negativa com apenas esses dados seria falsa. O contraexemplo usa pesos 0/2, não a sequência de pesos 1 dos inteiros reais; uma prova que use essa estrutura adicional ou outras informações aritméticas não é excluída. O resultado não diz que RH seja insuficiente para Legendre.

## 4. Confronto com a cauda de semiprimos da Etapa 30

Para theta fixo em (2/3,1), e n grande, todo l na janela com P^-(l)>n^theta é primo ou semiprimo distinto. Logo no conjunto rugoso:

    sum W_n(l) a_+(l) = 2 sum_{semiprimos rugosos} W_n(l),
    sum W_n(l) a_-(l) = 2 sum_{primos} W_n(l).

A extensão ponderada da cota da Etapa 30, obtida por superníveis do kernel unimodal (como o polinômio escolhido), dá para o primeiro modelo limite superior normalizado por u_n=H_n/(2log n) de 128(1-theta). Por exemplo theta=0.999 dá 0.128. Para o segundo modelo, a estimativa de segundo momento para von Mangoldt da Etapa 27, sob RH, implica massa normalizada tendendo a 2 fora de o(N) janelas por bloco: a contribuição de potências próprias é O_w(log n loglog n), e log p=2log n+O(1/n) na janela. Pode-se aplicar Chebyshev com tolerância 1/log n à cota da Etapa 27. Essa comparação ilustra o contraste de massas no corte alto, apesar dos dados de Tipo I comparáveis. Depende das estimativas das Etapas 27 e 30, ao contrário da demonstração de paridade da seção 3, que é independente delas.

A cota inferior >0.64 u_n formulada na Etapa 30 para a sequência original e theta=0.99 permanece não demonstrada. Não alegamos que a cota específica seja refutada para a sequência original nem para o mesmo theta por estes modelos. O modelo a_+ mostra especificamente que uma inferência de existência de primos válida para todos os pesos a partir dos dados divisores isolados não pode ser correta. Em particular, a estratégia de aumentar somente o nível do crivo superior não resolve a necessidade de informação de paridade.

## 5. Um teste bilinear que de fato distingue as paridades

Para 0<a<b<1 fixos, defina

    T_±(n)=sum_{n^a<r<=n^b,m>=1} lambda(r)lambda(m) W_n(rm) a_±(rm).

Pela multiplicatividade completa,

    T_+(n)-T_-(n)=2 sum_{n^a<r<=n^b,m>=1} W_n(rm)
                =2 H_n (b-a) log n+o(H_n).

A última igualdade vem do mesmo Poisson: sum_m W_n(rm)=H_n/r+O_w(r/H_n); a soma dos erros é O(n^(2b-1))=o(H_n), e a soma harmônica entre os cortes é (b-a)log n+O(n^-a). Trata-se de uma identidade e estimativa geométrica incondicionais, mesmo sem RH. Ela exibe informação bilinear que distingue os modelos: não é uma cota de cancelamento para a soma sobre os inteiros originais, nem se infere de estimativas apenas de múltiplos. Não se reivindica que tal teste seja suficiente para provar Legendre. O alvo futuro deve explorar uma desigualdade bilinear sensível à paridade, com peso e sinal aproveitáveis no crivo, não somente mais dados de Tipo I.

## 6. Execução local e limites

    python research/esmeralda/liouville_parity_test.py --test
    python research/esmeralda/liouville_parity_test.py

7/7 testes passaram, em 0.020 s. Testes exatos: multiplicatividade, convolução de quadrados, convolução logarítmica com pesos inteiros, identidade local de paridade, separação bilinear, orçamento de expoentes e classificação em primos/semiprimos no corte rugoso. A avaliação numérica usa NumPy, crivo inteiro de primalidade e Liouville, e pesos flutuantes. Não certifica Plancherel, a hipótese de Riemann ou os teoremas assintóticos.

Blocos N<=n<2N, D=floor(N^(3/4)), kernel beta(3,3). As primeiras três colunas de erro são médias sobre as N janelas da soma absoluta até D, dividida por H_n; a coluna d=1 é o segundo momento de L_1, normalizado por N².

| N | D | erro +/H | erro -/H | erro assinado/H | erro geométrico/H | segundo momento d=1/N² |
|---:|---:|---:|---:|---:|---:|---:|
|32|13|0.604075956|0.60402276|0.604048511|0.000476050733|3.80546107|
|64|22|0.575101835|0.575126447|0.57511394|0.000279528838|4.94567632|
|128|38|0.513103625|0.513108055|0.513105785|0.000169961562|4.20119829|
|256|64|0.511558444|0.51156175|0.511560085|0.0000992120761|4.01938829|
|512|107|0.485915146|0.485914603|0.485914864|0.0000570201137|4.38574307|
|1024|181|0.44626551|0.44626528|0.446265392|0.0000343912048|4.20255312|

Crivo até 4*1024²=4.194.304. No bloco N=1024, com z=floor(n^.99) (valor flutuante utilizado apenas no diagnóstico), contagem sem peso: 213922 primos, 4043 inteiros rugosos de paridade par e 213922 de paridade ímpar. As classes têm exatamente os suportes descritos; os pesos a_± dobrariam as contagens. Os erros relativos finitos ainda são grandes, e não são estimativas de constantes assintóticas. Nenhuma certificação de precisão dirigida.

Hash Git local do código efetivamente executado: 2a0a3c249711930d803add8a82604c084b58ec40.

## 7. Decisão

A prova da seção 2 é um controle de energia sobre Liouville derivado da holomorfia e do crescimento de F à direita da reta crítica. Uma única janela pode ainda ter discrepância de ordem H_n; a cota quadrática, mesmo com ganho de potência no conjunto excepcional, não exclui essa possibilidade. Não se provou sinal favorável na soma dos rugosos da Etapa 30 nem ganho pontual para os semiprimos intermediários.

Após a obstrução quantitativa da seção 3, suspender o objetivo de obter uma cota inferior de primos via somente estimativas de múltiplos e crivo superior. Para retomar a via do crivo, exigir uma estimativa bilinear adicional genuinamente sensível à paridade. Alternativamente, revisitar a fórmula explícita e a correlação espectral com um mecanismo que trate as poucas exceções restantes. A auditoria formal independente da prova upstream de RH continua separada.

Main e prova upstream preservadas; nenhum PR, merge, build remoto ou gasto iniciado. Revisão independente, formalização em Lean e originalidade científica não estabelecidas. Legendre permanece em aberto.
