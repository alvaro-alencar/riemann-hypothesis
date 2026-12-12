# Etapa 73 — Majorante pontual do núcleo quase equilibrado sem observar divisores longos

11/12/2026. Base c26d14dba62089509af5e147d3a81c412d2ec93e. Lidas 69,71,72,67–68,48,50–51 e 34–35 no commit cab7e815b196141927deb0db14c96c5bd9d8a7af. Mudança de método: em vez de exigir uma assíntota de incidências para pares próximos de n^(4/3), obter uma cota superior real para a massa dos próprios triplos que seriam invisíveis nesse nível. Resultado incondicional em RH, sem alegação de originalidade. Não é uma prova de Legendre.

## 1. Enunciado

X=n², H=2n+1, B=(n+1)², W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. Para 0<delta<=1/25 FIXO, d=4/3-delta, c=2/3-delta, b=2/3+delta, defina

    T_delta(n) = sum W(p q r)

sobre primos distintos p<q<r, X<pqr<B, pq>n^d (equivalentemente todos os três pares excedem n^d).

Então em TODAS as janelas, sem RH,

    limsup T_delta(n) log n/H <= J(delta),
    J(delta) = 2/(3 delta) integral_c^b (u-c)/(u(1-u)) du.

Em particular, J(delta)=6 delta+O(delta²) quando delta->0. Para delta=1/25,

    J(1/25) <= 47475/191807 < 1/4.

Assim a massa dos triplos invisíveis já é estritamente menor que H/(4 log n) quando o nível de invisibilidade é n^(97/75) (aprox. n^1.29333), sem necessitar de um teorema de incidências até n^(4/3). A cota não afirma que seja possível observar todas as incidências até n^(97/75); é um controle do resíduo que restaria nesse nível. A restrição de coprimalidade com qualquer Q apenas diminui esta soma positiva.

## 2. Geometria e cobertura ponderada

Para cada fator primo p de um triplo em T_delta, os dois pares que contêm p excedem n^d, logo p t>n^(2d) e p>n^(2d)/B. O par complementar excede n^d, logo p<B/n^d. Consequentemente todos os fatores estão entre n^(2/3-2delta)/(1+1/n)^2 e n^(2/3+delta)(1+1/n)^2. Ponha u(p)=log p/log n,

    y(p)=(u(p)-c)_+/(3 delta).

Como sum u(p)=log t/log n>2, temos sum y(p) >= (2-3c)/(3delta)=1, estritamente. Logo, contando apenas os fatores com y>0,

    T_delta(n) <= sum_{n^c<p<B/n^d} y(p) sum_m W(pm) 1_{P^-(m)>D_p},

desde que D_p seja inferior aos demais fatores em todos os triplos. Aqui podemos majorar com todos os cofatores rugosos, sem exigir que sejam semiprimos. O peso y é não negativo e limitado por constante para delta fixo, e evita a perda da faixa inferior inteira n^(2/3-2delta). Não há hipótese probabilística sobre os três primos.

## 3. Crivo unidimensional com nível dependente de p

Escolha D_p=floor(sqrt(H/p)/log n). Uniformemente na faixa externa acima, D_p tende a infinito e log D_p=(1-u(p)) log n/2+O(loglog n). Também D_p<<n^((1-c)/2), inferior a todos os fatores de qualquer triplo admissível, pois (1-c)/2<=14/75, enquanto 2/3-2delta>=44/75.

Para um intervalo real J de comprimento h' dentro da janela, a contagem de cofatores m com pm em J e P^-(m)>D é no máximo

    h'/(p G(D)) + D²,
    G(D)=sum_{e<=D} mu²(e)/phi(e).

Para conferir a constante, tome pesos Selberg suportados em e<=D, com lambda_1=1,

    lambda_e=mu(e)e/[phi(e)G(D)] sum_{k<=D/e,(k,e)=1} mu²(k)/phi(k).

O quadrado de sum_{e|m}lambda_e vale 1 nos cofatores rugosos, e é sempre não negativo. Para e livre de quadrados, G(D) >= (e/phi(e)) sum_{k<=D/e,(k,e)=1}mu²(k)/phi(k), obtido incluindo todos os rk com r|e; logo |lambda_e|<=1. A identidade diagonal

    sum_{i,j<=D} lambda_i lambda_j/[i,j]
      = sum_{s<=D} phi(s)(sum_{i<=D,s|i}lambda_i/i)^2 = 1/G(D)

segue de gcd(i,j)=sum_{s|i,j}phi(s) e inversão de Möbius: de fato o somatório interno é mu(s)/(phi(s)G(D)) para s livre de quadrados e zero nos demais. Para verificar a inversão, defina z_s=mu(s)/(phi(s)G(D)); a fórmula lambda_i/i=sum_{k<=D/i}mu(k)z_{ik} reproduz exatamente os pesos dados, inclusive os não livres de quadrados. A contagem de múltiplos de [i,j] no intervalo de m tem erro absoluto <=1, então o resto é <=D². Isso justifica a cota sem citar uma forma de Brun–Titchmarsh para semiprimos.

Temos G(D)=log D+O(1): a série de mu²(e)/phi(e) fatoriza como zeta(1+s) vezes o produto de 1+(p^-s-p^-2s)/(p(p-1)); os coeficientes deste último têm soma absoluta com peso 1+log k finita e soma 1. A convolução com 1/k e a soma harmônica fornecem a afirmação, como na Etapa 51.

Por integração sobre os superníveis de W (intervalos, por unimodalidade), o termo h' é substituído por H, e o resto por ||w||_infty D², com ||w||_infty=15/8. Portanto

    sum_m W(pm) 1_{P^-(m)>D_p} <= H/[p G(D_p)] + (15/8)D_p².

Fonte primária contextual: A. Selberg, The general sieve-method and its place in prime number theory, ICM 1950, pp.286–292, https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294 . O texto inicial foi recuperado pela busca; abertura e screenshot falharam nesta rodada, não alegamos inspeção visual. A diagonal específica acima foi demonstrada, não atribuída ao artigo como enunciado literal.

## 4. Soma sobre primos e constante explícita

Como D_p²<=H/(p log² n), a soma dos restos, com y(p) limitado, é O_delta(H/log² n), por Mertens na faixa fixa [c,b]. E, uniformemente, G(D_p)=[(1-u(p))/2]log n+O(loglog n). A medida de reciprocidade dos primos no ponto u=log p/log n converge em compactos positivos a du/u pelo TNP e somação parcial. O corte superior B/n^d difere de n^b por fator 1+O(1/n), absorvido em uma faixa de largura arbitrariamente pequena em u. Segue

    limsup T_delta(n) log n/H
      <= 2 integral_c^b y(u)/(u(1-u)) du = J(delta).

Não se usa o TNP em intervalos entre quadrados. Os erros das somas sobre p e do crivo são uniformes em n, para delta fixa. O limite delta->0 é tomado DEPOIS do limsup. Para delta variável tendendo a zero, a monotonicidade de T_delta em delta e o resultado para todo delta fixo dão T_delta(n)=o(H/log n). Isso inclui triplos com fatores n^(2/3+o(1)), desde que o o(1) seja uniforme na classe (se necessário use um delta(n)>0 ligeiramente maior para incorporar o termo O(1/n log n)). Para o desenvolvimento de J, a integral de (u-c) sobre [c,b] é 2delta², e 1/[u(1-u)]=9/2+O(delta), dando J=6delta+O(delta²).

Para delta=1/25, c=47/75, b=53/75. f(u)=1/[u(1-u)]=1/u+1/(1-u) é convexa. Logo f(u) está abaixo de sua corda entre c e b. Integrando a corda com peso u-c resulta

    J <= 2(b-c)^2/(3delta) [f(c)/6+f(b)/3]
       = 47475/191807 = 0.247514428566... < 1/4.

A desigualdade estrita é racional (4*47475=189900<191807). O valor da integral, apenas diagnóstico, é J=0.2457233187... . A margem provada usa a cota racional, não esse decimal.

## 5. Consequência para o contramodelo da Etapa 67

Na classe restrita da Etapa 67, se todas as incidências até D=n^(97/75) fossem preservadas, cada triplo que pode ser reduzido deve ter todos os pares >D: os divisores compostos próprios dos semiprimos não aparecem abaixo de n², e nenhum outro triplo ganha massa. Alternativamente, se os triplos da região complementar forem descartados por alguma informação externa, a capacidade residual satisfaz C'<=2 T_delta pela igualdade de massa da Etapa 67. Assim

    limsup C' log n/H <= 94950/191807 < 1/2.

Na escala LOGARÍTMICA de contribuição dos primos removidos, S'<=log B C', dando limsup S'/H<=189900/191807<1. Isto é uma cota pontual de capacidade do mecanismo de compensação restrito, sem dividir pela quantidade de primos da própria janela. H/(2 log n) é somente a escala de referência de contagem, não uma minorante demonstrada para os primos de uma janela. Se a preservação dos dados for aproximada, deve-se pagar separadamente pela massa removida nos triplos observáveis; não se presume isso automaticamente.

Ganho metodológico: para controlar uma vizinhança da geometria equilibrada não precisamos de assíntotas de todos os seus pares; basta um crivo positivo nos cofatores de um único primo com cobertura logarítmica. A fronteira geométrica de necessidade de informação pode ser relaxada de 4/3 para 97/75 neste sentido restrito. Ainda há uma faixa entre 5/4 (supremo do majorante Robert–Sargos da Etapa 72, apenas em certas geometrias) e 97/75, além das regiões equilibradas e outras geometrias que a Etapa 72 não cobre mesmo abaixo de 5/4. Não reivindicamos fechamento de nenhuma dessas lacunas. A cota T_delta é de uma população de paridade ÍMPAR, neutra em A, e não uma cota de toda a parcela par E_Q. Não há nova melhoria para quadrados próprios, nem demonstração de Legendre/RH.

## 6. Testes efetivamente executados

balanced_triple_sieve_capacity_test.js, corpo de run executado em V8 antes da publicação de sua representação textual. Pesos de Selberg e identidade diagonal em frações exatas BigInt para níveis 1..32. 528 verificações dos limites de pesos, 32 identidades diagonais, 288 expansões e cotas de intervalos, 7021 verificações de valor unitário nos rugosos. A constante racional foi verificada exatamente. Fatoração segmentada em dez janelas, 92 triplos admissíveis, 276 verificações geométricas e 92 de cobertura em potências inteiras BigInt. A cadeia ponderada foi comparada numericamente em 10 janelas; usa numeradores BigInt de W para a contagem rugosa, logaritmos e divisões em ponto flutuante. O nível diagnóstico D=floor(sqrt(H/p)) é diferente do nível assintótico /log n, para evitar níveis triviais nas escalas pequenas. A majorante finita inclui seu erro D². Testes não certificam TNP, limite assintótico nem Lean.

|n|triplos|primos na banda|T log(n)/H|cobertura|rugosos|majorante finita|
|---:|---:|---:|---:|---:|---:|---:|
|128|0|3|0.00000000|0.00000000|0.11096769|0.34059985|
|256|0|4|0.00000000|0.00000000|0.06739280|0.36441132|
|512|1|7|0.01098377|0.01101637|0.07752883|0.40188621|
|1024|0|11|0.00000000|0.00000000|0.07913051|0.45007434|
|2048|4|17|0.00407579|0.00415457|0.08207575|0.49825619|
|4096|5|29|0.00454071|0.00525167|0.08757238|0.57850636|
|8192|4|45|0.00211367|0.00211915|0.08783203|0.63166320|
|16384|10|77|0.00225525|0.00229174|0.09391217|0.71328548|
|32768|22|122|0.00380267|0.00397845|0.09566237|0.76732036|
|65536|46|195|0.00391401|0.00407124|0.09706884|0.82873375|

Exemplos físicos: [{"n":512,"t":262727,"f":[59,61,73]},{"n":2048,"t":4194469,"f":[103,193,211]},{"n":2048,"t":4194721,"f":[107,197,199]},{"n":2048,"t":4196461,"f":[127,173,191]},{"n":2048,"t":4198267,"f":[101,197,211]}].

Sem revisão independente, limiar efetivo, avaliação de originalidade ou certificação Lean. Sem merge, PR, build remoto oneroso ou gasto externo solicitado.
