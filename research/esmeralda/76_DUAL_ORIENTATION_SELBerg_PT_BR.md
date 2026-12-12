# Etapa 76 — Nível adaptativo em ambas as orientações e novas cotas físicas de semiprimos

12/12/2026. Base 7346ce8234ffa77f9998e9941f0bbcc6a19dbdff. Lidas 75, 74, 35, 38, 51, 22, 30 e 50. O primeiro pedido de 74 usou nome com capitalização incorreta (404), corrigido pela listagem e leitura do nome exato. Mudança metodológica: otimizar qual das duas variáveis recíprocas fica isolada em Robert–Sargos, e estender a faixa do crivo agregado para além de 3/4. Não se tenta isolar a frequência (expoente 1 proibido). Resultado incondicional em RH, sem reivindicação de originalidade.

## 1. Enunciado

X=n², H=2n+1, B=X+H, W(t)=w((t-X)/H), w(v)=30v²(1-v)² em [0,1], zero fora. E^(2)_[a,b],Q é a soma física de W(t) A(t) sobre semiprimos distintos t=pq, p<q, (t,Q)=1, n^a<=p<=n^b. A(t)=2log p. Uniformemente em Q arbitrário, para 0<=a<b<1,

    limsup E^(2)_[a,b],Q/H <= 2 integral_a^b du/L(u),

    L(u) = 1/2-u/4              (0<u<=1/2)
           3(1-u)/4             (1/2<=u<=3/5)
           1/2-u/3              (3/5<=u<=3/4)
           1-u                  (3/4<=u<1).

Uniformidade em Q significa que o limsup pode incluir supremum sobre Q para cada n; retiramos (t,Q)=1 na majorante positiva. Convenções de extremos são inócuas, pela possibilidade de ampliar bandas por h>0 fixo e depois deixar h->0. A versão com pesos externos limitados, descrita abaixo, também estende o lema da etapa 75.

Em particular,

    limsup E^(2)_[0,2/5],Q/H <= 8log(5/4) < 1.8;
    limsup E^(2)_[3/4,9/10],Q/H <= 2log(5/2) < 1.85.

Na segunda faixa a constante de Brun–Titchmarsh da etapa 51/22 era 4log(5/2), precisamente o dobro. A etapa 75 não cobria b>3/4. Na primeira faixa, Brun–Titchmarsh daria 4log(5/3)>2. Ainda não se controla o total de E_Q abaixo de 2H com margem fixa.

## 2. Otimização do nível de crivo agregado

Fixe 0<a<b<1 e 0<epsilon<L(b) suficientemente pequeno. Tome ell=L(b)-epsilon, L0=floor(n^ell). Use os mesmos pesos quadráticos lambda_i, alpha(d), G da etapa 75: lambda_1=1, |lambda_i|<=1, alpha(d)=sum_[i,j]=d lambda_i lambda_j, G=log L0+O(1) e sum alpha(d)/d=1/G. A identidade diagonal e os limites de pesos foram reexaminados e testados em frações exatas. Para primos p na banda [n^a,n^b], y(p) de módulo <=C arbitrário (inclusive complexo), a expansão por Poisson da soma

    S=sum_p y(p) sum_m W(pm) (sum_{i|m,i<=L0}lambda_i)^2

tem modo zero H/G sum_p y(p)/p. Afirmamos erro O(n^(1-eta)) para algum eta>0 dependente de a,b,epsilon. Para y>=0, S é majorante dos cofatores sem fator <=L0. Em particular q>n>L0 nos semiprimos da janela. Não se exige p>L0, pois crivamos m, não pm.

Escreva p~P, d~R, D=PR, h~K, U=D/H. Os coeficientes alpha(d) são O_sigma(n^sigma) para todo sigma>0. O teorema 1 (1.3), com hipóteses em (1.1), de Robert–Sargos, Three-dimensional exponential sums with monomials, J. reine angew. Math. 591 (2006), pp.1–2, foi conferido visualmente nesta rodada no PDF original https://perso.univ-st-etienne.fr/rool6510/robert-2006-crelle.pdf. Permite coeficientes arbitrários A(h,p) B(d), ou A(h,d) B(p), mas NÃO isolar h (alpha=1 viola a hipótese). Nas duas orientações permitidas a variável isolada tem expoente -1, as demais 1,-1.

A amplitude é H/(pd) what(hH/(pd)). O desacoplamento da etapa 75 vale nas duas orientações: com z=log(pd/D) e corte suave igual a 1 na caixa, os coeficientes da série de Fourier em z da função U^-1 exp(-z) what((h/U)exp(-z)) têm envelope cuja soma é O(U^-1 V^-2 log(2V)), V=1+K/U. Isso resulta das três integrações por partes da transformada de w e suas duas primeiras derivadas e de duas integrações por partes da série em z. Cada fator exp(i c j z) se separa em p,d, e o coeficiente restante depende apenas de h. Não há corte cruzado. H, D, U podem ter fatores constantes de caixa; o modo h=1 isolado é incluído como na etapa 75, e h<0 por conjugação. Para U>=1, somar K dyádico, com perda arbitrariamente pequena, dá na orientação A (d isolado)

    n^(1/2) D^(1/2) R^-1/4 + n^(1/4)D^(3/4)P^-1/4
        + D R^-1/2 + D n^-1/2.

Na orientação B (p isolado), troque P,R. Com u=log P/log n, v=log R/log n, os quatro expoentes de A são

    1/2+u/2+v/4, 1/4+u/2+3v/4, u+v/2, u+v-1/2.

Os de B são os mesmos com u,v permutados. Como u<=b+O(1/log n), v<=2ell+O(1/log n), todos crescem em ambas as variáveis. O maior nível permitido pela orientação A é ell_A=min(1-b,1/2-b/3); o de B é ell_B=min(1/2-b/4,3(1-b)/4). A quarta desigualdade u+v<3/2 é redundante para ambas (nos níveis máximos permitidos, u+v-1/2<=3/4). A escolha de ell=max(ell_A,ell_B)-epsilon garante folga estrita nos quatro expoentes da orientação escolhida. As duas funções têm máximo exatamente L(b) da seção 1, por comparação das quatro retas em [0,1]. Não se maximiza sobre orientações proibidas.

### Frequências na escala U<1 e fatores pequenos

O argumento exige a<1 e b<1 FIXOS; não se invoca a etapa 75 fora da faixa sem conferir as perdas. Escolha kappa>0 suficientemente pequeno, por exemplo kappa=min(a,1-b,1/1000)/10. Para D<=n^(1-kappa), as duas integrações por partes dão erro por produto O(pd/H), e a multiplicidade de representações e alpha(d) são n^o(1). A soma é O(n^(1-2kappa+o(1))). Para n^(1-kappa)<D<H, P>>n^a, R>>n^(1-b-kappa). Seja M a variável isolada e N a outra; ambas são >> n^m0, m0=min(a,1-b-kappa)>2kappa. No teorema, antes do envelope, os quatro fatores são (n²/(D² M))^(1/4), (K N)^(-1/4), M^-1/2, (K n²/D)^(-1/2). Para K>=1 são O(n^((2kappa-m0)/4)), O(n^-m0/4), O(n^-m0/2), O(n^-1/2), respectivamente, todos com economia de potência. Multiplicar KD pelo envelope dá <<H U²/K log(2+2K/U) <= H/K log(2+2K/U); a série em K dyádico converge com a perda K^sigma para sigma<1/2. O log de 1/U custa O(log n). Tome sigma e as perdas divisor/log menores que a folga mínima das três regiões. Há apenas O(log² n) caixas. Assim S tem a assíntota alegada. Este argumento cobre a=pequeno fixo, não a=0 diretamente.

## 3. Integração e constantes

Para semiprimos, tome y(p)=2log p/log n. Em uma banda [a,b], o lema dá limsup E^(2)/H <=2(b-a)/(L(b)-epsilon), por TNP e somação parcial. Divida qualquer intervalo compacto de (0,1) em um número finito de bandas, cada uma com sua orientação e nível próprios. Primeiro n->infinito, depois epsilon->0 e refine a partição; L é positiva, contínua e decrescente. Para a=0, remova p<=n^h com h>0 fixo usando a etapa 22 (multiplicar seu coeficiente log p por 2) ou Montgomery–Vaughan, The large sieve, Mathematika 20 (1973), teorema 2 e eq. (1.12), p.121, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf (página conferida visualmente nesta rodada). Com partição física do kernel e Mertens, essa borda custa <=4log(1/(1-h)), que tende a zero quando h->0. Logo obtemos o enunciado até a=0, sem supor uniformidade em a variável.

Para certificações racionais FIXAS, use epsilon=1/10000 e 256 bandas iguais. Como L decresce, a soma de 2 vezes comprimento/nível no extremo direito majoriza a integral. Para [0,2/5], use primeiro h=1/100 e 4log(1/(1-h))<=4h/(1-h), depois 256 bandas de h a 2/5. Cada parcela foi arredondada PARA CIMA na escala 10^9 em aritmética BigInt. Resultados:

    E^(2)_[0,2/5]/H limsup <= 1786591253/10^9 < 1.8,
    E^(2)_[3/4,9/10]/H limsup <= 1837307806/10^9 < 1.85.

## 4. Combinação com o crivo de dimensão dois

A etapa 30, seção 5, fornece para a massa ponderada de semiprimos com menor fator >n^theta, theta>2/3 fixo, limsup T_theta log n/H<=32(1-theta), via contagem em subintervalos uniforme e integração por superníveis de W. Como A=2log p<=2log n, segue limsup E^(2)_[theta,1]/H<=64(1-theta). Não se alega uma nova prova dessa entrada nesta rodada; lemos a demonstração, incluindo a constante 1/2 de G(D)/log² D. Usando nosso novo resultado para [9/10,31/32], depois a etapa 30 para [31/32,1], obtemos

    limsup E^(2)_[9/10,1]/H <= 2log(16/5)+2 < 4.35,

em vez de 6.4 pela etapa 30 isolada. A escolha 31/32 minimiza 2log((1-9/10)/(1-theta))+64(1-theta) nesta faixa, por derivação. Certificação com 256 bandas e epsilon=1/10000: 4336655300/10^9<4.35. O limsup dos somatórios positivos é subaditivo; se um extremo for contado duas vezes, isso só aumenta a majorante. Trata-se de cota para uma parcela física de E_Q; nenhuma compensação dos setores de quatro ou mais fatores foi presumida. O orçamento global obtido por somar as bandas continua excessivo, mesmo sem esses setores; o limite decisivo <2 não foi alcançado. Não há novo controle dos quadrados próprios.

## 5. Testes executados nesta rodada

dual_orientation_selberg_test.js, corpo run executado em V8, seguido da publicação do mesmo texto. 1998 verificações racionais da fórmula de L e comparação com o nível de BT; 5994 verificações de folga dos expoentes em grade racional e da margem de frequências baixas; 9 diagonais de Selberg em frações BigInt, 54 limites de pesos, 432 expansões locais ponderadas exatas e 716 verificações da unidade nos cofatores rugosos. As três constantes racionais foram certificadas por somas superiores. 218368 reconstruções de fatoração em seis janelas, com crivo segmentado até n, não até n². Logs e classificação de bandas do diagnóstico abaixo usam ponto flutuante; não certificam limites assintóticos.

|n|semiprimos nas três faixas 0–.4 / .75–.9 / .9–1|E/H nas mesmas faixas|
|---:|---|---|
|128|33 / 11 / 4|0.2978216 / 0.3628188 / 0.1602020|
|512|127 / 21 / 18|0.3415757 / 0.2082502 / 0.1759904|
|2048|449 / 80 / 59|0.3161628 / 0.2476400 / 0.2015411|
|8192|1623 / 293 / 186|0.3075943 / 0.2754509 / 0.2001022|
|32768|5912 / 965 / 666|0.3235334 / 0.2553656 / 0.1977099|
|65536|11461 / 1867 / 1199|0.3347212 / 0.2588226 / 0.1916647|

Os testes não certificam Robert–Sargos, os limites assintóticos ou a prova anterior da etapa 30. Não houve revisão independente, formalização Lean, limiar efetivo ou avaliação de originalidade. Não se resolveu Legendre/RH. Sem merge, PR, build remoto oneroso ou despesa externa.
