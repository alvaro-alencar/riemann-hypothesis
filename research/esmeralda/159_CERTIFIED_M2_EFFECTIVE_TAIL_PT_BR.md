# Etapa 159 — Segundo coeficiente certificado e cauda efetiva do principal profundo

15/12/2026. HEAD inicial 2217fb376b9489baf1b480accf593bd587e1fcf7 (158), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 156–158 e o código de 158. Resultado sobre a série contínua auxiliar, NÃO sobre E_Q/H. Não reivindicamos prioridade científica, nem revisão independente, nem formalização em Lean.

## 1. Resultados

Conserve m_k, g_a e D_c da 158. Obtemos incondicionalmente

    m_2 = 11/8 - pi²/24 - I,
    I = (1/3) integral_0^1 (-log s)/(1+s) * integral_0^s u²/(2+u) du ds,
    0.962012687 < m_2 < 0.962012689.

Em particular I>0. O intervalo decimal é certificado por comparações racionais exatas e os limites analíticos abaixo, não por Monte Carlo.

Além disso, escrevendo T_K=sum_{k>=K} m_k,

    T_K < 550 (20/21)^K, K>=1,
    T_K < (121/8)(K+1)(33/35)^K, K>=17.

A segunda estimativa é efetiva, com constante explícita e decaimento mais rápido que o O((20/21)^K) de 158. A série a ser aproximada fica entre a soma parcial exata até K-1 e essa soma mais T_K. Para o principal profundo da 158, multiplica-se tudo por exp(-2 gamma). Não se demonstrou que o limite excede 2: os outros coeficientes ainda não têm intervalos determinísticos suficientemente estreitos. O erro de truncagem acima NÃO é o erro de integração dos coeficientes finitos.

## 2. Geometria de quatro âncoras (rederivação, com sinais)

Sejam 0<a<=b<=c<=e e T(x)=max(0,min(2a,a+b-|x|)), de área 4ab. A norma normalizada de D_e D_c [T/(4ab)] é

    rho_2 = 1 - h²/(4ab) - j²/(12ab),
    h=(a+b-c)_+, j=(a+b+c-2e)_+.

Com sinal positivo temos os centros +(c+e) e -(c+e); com sinal negativo os centros +(e-c) e -(e-c). Os suportes dos positivos são disjuntos, pois c+e>=2b>=a+b. No suporte do positivo à direita, qualquer interseção com um negativo está na cauda ascendente do positivo e na cauda descendente do negativo: a distância entre os centros é 2c ou 2e, ambas >=2b. Ponha B=a+b, y=x-(c+e-B), H=B-c, J=B-e. Se H<=0 não há perda. Caso contrário 0<=h=H<=a e, na região de interseção, o positivo é y e a soma dos negativos é

    (2H-y)_+ + (2J-y)_+.

Fora dela não há mínimo positivo. Se J<=H/2, o ponto de cruzamento fica em y=H, e a área do mínimo é H² (a segunda cauda está abaixo do ponto de cruzamento e não modifica o mínimo). Se J>H/2, o cruzamento é y=2(H+J)/3<=2J; a área é

    2H²+2J² - 2(H+J)²/3 = H²+(2J-H)²/3.

As áreas à esquerda e à direita coincidem. A perda na norma da soma não normalizada é duas vezes a integral do mínimo; dividindo por 16ab (massa total das quatro translações) resulta a fórmula. Inclui empates c=e, h=0 e j=0. A identidade foi testada independentemente por integração exata das funções afins por partes; não é uma hipótese de independência de fatores aritméticos.

## 3. Integração exata do coeficiente m_2

Na parametrização da 158 fixe b=1, a uniforme em (0,1). A densidade de c é 2/c³ para c>=1; condicionada a c, a de e é 2c²/e³ para e>=c. Assim a perda adicional relativamente a m_1 é

    I = integral_0^1 1/(3a) integral_1^(1+a) dc/c
                       integral_c^((1+a+c)/2) (1+a+c-2e)² de/e³ da.

A integral interna é F(t), t=(1+a)/c, onde

    F(t)=t²/2-3t+5/2+4 log((1+t)/2),
    F(1)=0, F'(t)=(t-1)²/(t+1).

Verificação: a primitiva em e é -(1+a+c)²/(2e²)+4(1+a+c)/e+4 log e. Substitua t=(1+a)/c, depois s=t-1. Por Tonelli (integrando não negativo) a integral de a em [s,1] dá -log s. Isso fornece I da seção 1. O sinal da correção é negativo, consistente com contração L1.

Certificação racional: para N par use
    F(1+s) >= A_N(s)=sum_{j=0}^{N-1} (-1)^j s^(j+3)/(2^(j+1)(j+3)) >=0,
    0<= F(1+s)-A_N(s) <= s^(N+3)/(2^(N+1)(N+3)),
    1/(1+s) >= P_N(s)=sum_{l=0}^{N-1}(1-s)^l/2^(l+1),
    0<=1/(1+s)-P_N(s)<=2^(-N).
As duas primeiras desigualdades vêm da série geométrica alternada de 1/(2+u), integrada contra u². Ainda F(1+s)<=s³/6. A integral de A_N P_N (-log s)/3 é racional: expandir (1-s)^l e usar integral_0^1 s^v(-log s)ds=1/(v+1)². Denomine-a I_N. Separando a diferença de produtos, obtemos

    0 <= I-I_N <= 1/[3*2^(N+1)*(N+3)*(N+4)^2] + 1/[288*2^N].

Com N=24, o código verifica por BigInt as comparações da seção 1. Para pi, a identidade de Machin pi=16 arctan(1/5)-4 arctan(1/239) e 12 termos alternados dão limites racionais (dedutível pela fórmula de adição da tangente). A impressão decimal é apenas ilustrativa; a comparação do intervalo externo é exata.

## 4. Cauda efetiva (refinamento da 158 §3)

Use o mesmo processo de Poisson auxiliar de intensidade 2w db/b em [1,R], w>1. Ele parametriza as integrais da série, não a distribuição de divisores de inteiros reais. Denote por N o número de pontos, por f o resultado da aplicação de todas as diferenças ao g_a, por B=2(a+1+sum b) a extensão do suporte. Com t=7/5, v=1/t, temos

    sum_{k>=0} w^k m_k = 2 integral_1^infty R^(2w-2) E_w ||f||_1 dR/R.

A fórmula de Fourier da 158, com a convenção hat f(xi)=int f(x) exp(-i x xi) dx, usa |hat D_b|=|sin(b xi)|. Melhoramos a cota da integral oscilatória: para 0<A<C,
    integral_A^C cos u du/u >= -4/pi.
Se A<pi/2, retire a faixa positiva até min(C,pi/2). Para A>=pi/2, integração por partes dá limite inferior -1/C-1/A-(1/A-1/C)=-2/A>=-4/pi. A frequência zero tem integral log R>=0. Portanto, pela expansão de Poisson e Plancherel,

    E_w[t^N ||f||_2²] <= exp(4wt/pi) R^(w(t-2)) ||g_a||_2²
                      <= (1/2) exp(4wt/pi) R^(w(t-2)).

A segunda desigualdade segue de Young: g_a é a convolução da probabilidade uniforme em [-a,a] com a densidade 1/2 em [-1,1]. Pela outra identidade de Poisson,

    E_w[v^N B] = 2 R^(2w(v-1)) (a+1+2wv(R-1))
               <= 4 R^(1+2w(v-1))

quando wv<=1. Cauchy–Schwarz duas vezes, no espaço e na probabilidade, dá

    E_w ||f||_1 <= sqrt(2) exp(2wt/pi) R^((1+w(t+2/t-4))/2).

As constantes são uniformes em a. Inserindo na integral geradora e integrando (expoente negativo para 1<w<35/33),

    sum w^k m_k <= 4 sqrt(2) exp(2wt/pi) / [3-w(t+2/t)].

Aqui t+2/t=99/35. Para toda essa faixa wv<1 e 2wt<3<pi; usando sqrt(2)<3/2, exp(1)<11/4, segue

    T_K < (33/2) w^(-K) / [3-(99/35)w].

Com w=21/20, o denominador é 3/100; resulta a primeira cota. Para K>=17, escolha w=(35/33)K/(K+1)>1; o denominador é 3/(K+1) e (1+1/K)^K<11/4. Isto produz a segunda cota, sem constante implícita.

## 5. Evidência executada

Arquivo deep_sieve_certified_moments_test.js. Commit do código corrigido 3a3cab4ca1b0ca590a6543c0e481197677fe693a; blob d8b4100ab5f7ffc7dca4c450faa02de7079ebcbb. O corpo foi executado em V8 antes da primeira publicação e a versão corrigida foi executada a partir do texto recuperado do GitHub. Resultados:
- 14.196 identidades geométricas em logs sintéticos inteiros, incluindo 784 configurações com j>0 e 239 empates a+b+c=2e; todas aprovadas por aritmética racional.
- 576 termos da integração racional (N=24); I aproximadamente entre 0.001753795262103848 e 0.001753795469533718. Comparações exatas asseguram 0.962012687<m_2<0.962012689.
- Para T_K<0.01, K=216 basta; para T_K<0.001, K=259 basta; para T_K<0.0001, K=300 basta. Comparações exatas de ambas as cotas; os valores decimais indicativos são 0.009919015093972212, 0.000946576401068477 e 0.000098181697656850.
- A primeira execução tinha overflow na conversão de racionais grandes para Number (imprimia null na coluna de cauda); as comparações BigInt já eram válidas. Corrigida a apresentação por divisão inteira escalada e reexecutado o código, sem alterar as comparações.

Fonte primária de contexto para a passagem de Mertens da 158: J. B. Rosser e L. Schoenfeld, Approximate formulas for some functions of prime numbers (1962), eqs. (2.30)–(2.32), p.68, https://doi.org/10.1215/ijm/1255631807 ; PDF https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf, página impressa 68 conferida visualmente nesta rodada. Os novos cálculos acima são autônomos no modelo contínuo definido na 158; não se refez a transferência aritmética.

## 6. Limitações e decisão

A estimativa efetiva resolve a falta de constante explícita na cauda da série, não a dificuldade computacional de certificar todos os coeficientes. A enumeração ingênua de 2^k translações é impraticável para os cortes altos; para provar que o principal excede 2 bastaria uma soma parcial inferior certificada acima de 2 exp(2 gamma), sem usar a cauda. O cálculo exato de m_2 constitui uma verificação independente da quadratura experimental anterior, não uma certificação dos demais coeficientes. Uma exploração numérica de uma cota por soma de sobreposições de pares perdeu muita massa e a execução local foi encerrada por limite de recursos após k=9; não foi usada em nenhuma prova. Prioridade: buscar limites inferiores por projeções ou agrupamento eficiente e, separadamente, explorar a paridade real de U,V no crivo. Não houve ganho em R_Q ou na cota global E_Q/H<2, nem prova de Legendre ou RH. Nenhum force, merge, PR upstream ou build remoto solicitado.
