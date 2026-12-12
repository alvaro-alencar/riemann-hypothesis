# Etapa 74 — Crivo de Selberg agregado com nível n^(1/4) para o núcleo de triplos

12/12/2026. Base d7fbe77bd23f1dc6e3182c8107a59b15646b3e7a. Lidas 67, 72, 73, 38, 48–51 e 35 (commit cab7e815b196141927deb0db14c96c5bd9d8a7af). Resultado incondicional em RH, sem reivindicação de originalidade. Em vez de estimar o erro D_p² separadamente para cada primo, agregamos os restos assinados dos pesos quadráticos por Robert–Sargos. Isto permite elevar o nível de Selberg sem supor distribuição de semiprimos em intervalos curtos.

## 1. Resultado

Mantenha X=n², B=(n+1)², H=B-X, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Para T_delta da Etapa 73 (massa dos triplos p<q<r na janela, com TODOS os pares >n^(4/3-delta)), obtemos para delta=1/16, d=61/48, c=29/48, b=35/48,

    limsup T_(1/16)(n) log n/H <= 248/1015 < 1/4.

O resultado anterior atingia a mesma tolerância com delta=1/25, d=97/75. Reduzimos o nível de observação hipoteticamente necessário de 1.29333... a 1.27083... (no sentido restrito da Etapa 73). Não afirmamos uma estimativa de incidências até esse novo nível. Não é cota da parcela par E_Q.

## 2. Cobertura e crivo

Para t=pqr em T, cada fator l satisfaz l B>n^(2d) e l<n^(-d)B, pois os pares que o contêm excedem n^d e seu par complementar também. Assim todos os fatores são >n^(13/24)/(1+1/n)^2. Defina y(p)=(log p/log n-c)_+/(3 delta). A soma dos três pesos é >1 porque log t/log n>2. A cobertura positiva é

    T <= sum_{n^c<p<B/n^d} y(p) sum_{m:P^-(m)>L} W(pm),

com L=floor(n^(1/4)), inferior a todos os fatores. O peso y é limitado por 1 para n grande; os primos externos são >L. Não se exige que os cofatores da majorante sejam semiprimos.

Use o peso quadrático de Selberg da Etapa 73 com o MESMO L para todos p:

    G=sum_{i<=L} mu²(i)/phi(i),
    lambda_i/i=sum_{k<=L/i} mu(k) mu(ik)/(phi(ik)G),
    alpha(a)=sum_{i,j<=L,[i,j]=a} lambda_i lambda_j.

A prova da Etapa 73 dá lambda_1=1, |lambda_i|<=1, G=log L+O(1), e sum_a alpha(a)/a=1/G. Relembre: a identidade diagonal usa gcd(i,j)=sum_{s|i,j} phi(s), seguida de inversão de Möbius. O limite |lambda_i|<=1 segue, para i livre de quadrados, incluindo em G os produtos rk com r|i e k<=L/i, (k,i)=1. G~log L com constante 1 pela convolução com 1/m e produto local 1+(p^-s-p^-2s)/(p(p-1)); os coeficientes do segundo fator são absolutamente somáveis com peso 1+log m e têm soma 1. Os pesos lambda_i não são a função de Liouville nesta seção.

Como o quadrado é 1 nos rugosos e >=0 nos demais,

    T <= sum_p y(p) sum_{a<=L²} alpha(a) sum_{j>=1} W(p a j) = S.

A soma S é não negativa, mas alpha(a) pode ter qualquer sinal. |alpha(a)|<=tau(a)^2<<_eps n^eps para todo eps>0. Não descartamos o sinal dos erros antes de agregá-los. Fonte contextual primária: Selberg, ICM 1950, The general sieve-method and its place in prime number theory, pp.286–292, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 (texto inicial recuperado na busca; nenhuma alegação de inspeção visual nesta rodada).

## 3. Lema de erro agregado

Provamos

    S = H/G sum_{n^c<p<B/n^d} y(p)/p + O(n^0.995).

Poisson em j (o suporte é positivo) dá H/(pa) sum_{h in Z} what(hH/(pa)) e(-h n²/(pa)). O modo zero é exatamente o termo principal, não exige RH. Para os não nulos, parta p e a em caixas diádicas (P,2P],(R,2R], D=PR; incorpore os cortes individuais e os pesos nos coeficientes. A variável p tem expoente em [c,b+o(1)], a<=n^1/2. O caso a=1 é tratado pela estimativa curta abaixo. Os limites de caixas podem diferir por constantes absolutas, irrelevantes nos expoentes. |alpha(a)|<<n^0.001, retirado como fator global para aplicar majorantes com coeficientes limitados.

Caixas D<=n^0.99: duas integrações por partes dão, para cada pa, soma absoluta dos modos não nulos O(pa/H). Cada inteiro pa tem <=tau(pa)<<n^epsilon representações e, junto do coeficiente alpha(a), o custo é O(n^0.981), usando uma única cota n^0.001 para o produto de funções divisor e somando todos os produtos <=4 n^0.99. Esta faixa inclui a=1. Não se soma novamente o fator n^0.001 nesta estimativa.

Caixas D>n^0.99: P>>n^c, P<<n^b, R>>n^(0.99-b), R<<n^1/2. Use o Teorema 1, eq. (1.3), pp.1–2, de O. Robert e P. Sargos, Three-dimensional exponential sums with monomials, J. reine angew. Math. 591 (2006), 1–20, https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf . As páginas 1–2 foram conferidas visualmente nesta rodada. Para h~K, p~P, a~R, fase e(X_f(h/K)(P/p)(R/a)), X_f=K n²/D>1, expoentes (1,-1,-1) satisfazem as hipóteses. A cota, com coeficientes A(h,p) B(a) de módulo <=1, é

    (KD)^(1+sigma) [(n²/(D²R))^(1/4)+(KP)^(-1/4)+R^(-1/2)+(K n²/D)^(-1/2)]

a menos de constante dependente de sigma. Escolha sigma=1/10000. Trate h=1 isoladamente por h'=2 e X_f=n²/(2D); constantes não mudam. Para sinais negativos conjugue os coeficientes e a fase. Não se precisa de primalidade da variável a: é essencial para a aplicação aos coeficientes de Selberg.

### Desacoplar a amplitude

Não há corte cruzado de produto nesta aplicação. Com U=D/H, z=log(pa/D) em [0,log 4], escolha chi suave de suporte em (-1,2), igual a 1 em [0,log4], e expanda periodicamente (período 4)

    g_h(z)=chi(z) U^-1 exp(-z) what((h/U) exp(-z)).

A Etapa 72 demonstra o envelope de coeficientes de Fourier, com V=1+K/U:

    |ghat_(h,j)|<=B_j,
    sum_j B_j << U^-1 V^-2 log(2V).

Para verificar: what e suas duas primeiras derivadas são O((1+|s|)^-3) por três integrações por partes incluindo os termos de fronteira de segunda derivada. As normas sup de g, g', g'' são O(U^-1 V^-3), O(U^-1 V^-2), O(U^-1 V^-1). Logo B_0<<U^-1 V^-2 e B_j<<U^-1 min(V^-2/|j|, V^-1/j²). Somar até V e a cauda prova a afirmação, com série absolutamente convergente. Cada modo e(jz/4) é separável em p,a e ghat_(h,j)/B_j depende apenas de h. Assim as hipóteses de Robert–Sargos são satisfeitas; não se trata a amplitude como coeficiente cruzado arbitrário. Isto vale também para U<1.

### Somar frequências: as duas escalas

Para U>=1, somar as caixas K como na Etapa 72: as somas de (K/U)^(1+sigma+j)(1+K/U)^-2 log(2+2K/U), j=0,-1/4,-1/2, são O(1). Após a amplitude, o limite por caixa de fatores (antes do custo de alpha) é

    (UD)^sigma [n^(1/2) D^(1/2) R^(-1/4)
       + n^(1/4) D^(3/4) P^(-1/4)
       + D R^(-1/2) + D n^(-1/2)].

Substituir D=PR ANTES de maximizar expoentes é crucial. Para u=log P/log n<=35/48+O(1/log n), v=log R/log n<=1/2+O(1/log n), os quatro expoentes são

    1/2+u/2+v/4 <=95/96,
    1/4+u/2+3v/4 <=95/96,
    u+v/2 <=47/48,
    u+v-1/2 <=35/48.

O fator (UD)^sigma custa no máximo n^0.00015. Junto de n^0.001 dos pesos e O(log² n) caixas (absorva por n^0.001), fica abaixo de n^0.995.

Para U<1 (mas D>n^0.99), não se usa a fórmula anterior com frequência fictícia K=U<1. Temos KD/U * V^-2 <= H U²/K <= H/K. Os fatores D^sigma, a série convergente sum_{K dyádico>=1} K^(-1+sigma) log(2K/U), e as O(log² n) caixas custam no máximo n^0.002, incluindo n^0.001 dos pesos se necessário aumentando a perda de logs para n^0.003 no total. Os quatro fatores entre colchetes do teorema, com K>=1, têm expoentes <= (0.02-(0.99-b))/4, -c/4, -(0.99-b)/2, -1/2, respectivamente. Todos estritamente negativos com ampla folga; após multiplicação por H e perdas n^0.003 o resultado é O(n^0.995). Isto cobre as caixas que atravessam a escala crítica. Não há truncagem descontrolada das frequências nem necessidade de uniformidade em intervalos arbitrários de p a.

## 4. Constante e consequência

Como G=(1/4)log n+O(1), por TNP e somação parcial (medida recíproca dos primos du/u em compactos positivos),

    limsup T log n/H <= 4 integral_c^b y(u)/u du
                       = 4/(3delta) [2delta-c log(b/c)].

O corte superior B/n^d difere de n^b por fator 1+O(1/n), absorvido numa banda de largura arbitrariamente pequena na variável u. Para majorante racional, a convexidade de 1/u implica que ela está abaixo da corda nos extremos c,b. Então

    4 integral_c^b y(u)/u du
      <= 4(b-c)^2/(3delta) [1/(6c)+1/(3b)]
       = (1/3)(8/29+16/35) = 248/1015 < 1/4.

A desigualdade é exata, pois 992<1015. Em relação à Etapa 73, o ganho é o nível de Selberg agregado n^1/4, em vez de n^((1-u)/2)/log n para cada primo. Assim para a classe restrita da Etapa 67, se os triplos fora desse núcleo forem excluídos por incidências preservadas, a massa removida C'<=2T satisfaz limsup C' log n/H <=496/1015<1/2, e S'/H<=992/1015<1 em limsup. Não se conhece uma minorante de C em cada janela; estas são cotas de capacidade, não prova de que a massa real de primos exceda a capacidade. Não se transfere a estimativa para outras geometrias sem verificar os expoentes.

Ainda há lacuna entre 5/4 (supremo da aplicação da Etapa 72 em certas geometrias) e 61/48, além de geometrias não cobertas abaixo de 5/4. A cota é para triplos de paridade ímpar, não para toda a parcela E_Q. Não há nova melhoria de quadrados próprios nem demonstração de Legendre/RH.

## 5. Testes executados

aggregated_selberg_triple_test.js: corpo da função run executado em V8; publicada sua representação textual. 40 identidades diagonais exatas, 820 verificações de limites dos pesos, 16000 verificações da expansão local por mmc, 831 verificações da expansão ponderada de janelas em BigInt, 1338 verificações geométricas exatas, 223 coberturas logarítmicas em ponto flutuante, 10 verificações de orçamento e constante racional. Os coeficientes do crivo são representados como inteiros sobre denominador comum G escalado; os pesos W têm numeradores BigInt sobre H^4. As somas com y e o termo principal usam ponto flutuante. Os testes não certificam a estimativa Robert–Sargos nem seu emprego assintótico.

|n|L|triplos|T log(n)/H|cobertura|crivo|termo principal|erro com sinal|
|---:|---:|---:|---:|---:|---:|---:|---:|
|128|3|0|0.000000000|0.000000000|0.090264747|0.087034908|0.003229839|
|256|4|0|0.000000000|0.000000000|0.110445483|0.109001804|0.001443679|
|512|4|1|0.010983773|0.011004634|0.129826305|0.129014411|0.000811893|
|1024|5|1|0.005716963|0.005722225|0.135765554|0.135315007|0.000450547|
|2048|6|6|0.010724820|0.011521642|0.132745587|0.133936189|-0.001190602|
|4096|8|8|0.008528579|0.008734397|0.135482169|0.137265540|-0.001783371|
|8192|9|13|0.008025972|0.008808218|0.157437172|0.155761121|0.001676052|
|16384|11|23|0.006754160|0.007059299|0.151452880|0.153074292|-0.001621413|
|32768|13|58|0.009554950|0.009719155|0.161006127|0.160089222|0.000916905|
|65536|16|113|0.009123360|0.009448055|0.157976684|0.158891585|-0.000914901|

Sem revisão independente, formalização Lean, limiar efetivo ou avaliação de originalidade. Nenhum merge, PR, build remoto oneroso ou gasto externo solicitado.
