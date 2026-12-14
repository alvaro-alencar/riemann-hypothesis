# Etapa 123 — Fronteira linear uniforme em bandas da primeira âncora

13/12/2026. HEAD inicial 3f13d8eba51db4fc0bfadf190cca7505ede4c876 (122), main 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 105,107–109,119–122 e as cotas de crivo 84,96. A etapa 121 otimiza um corte beta dependente de c, pagando uma perda [log(1/c)/loglog(1/c)]². Nesta rodada evitamos esse pagamento: o erro do crivo graduado de 108 já tem decaimento suficientemente rápido para somar a segunda âncora SEM perder a dependência linear da primeira. Resultado pontual sem RH, mas reutiliza o lema recíproco assinado de 105–108 e suas estimativas de restos, ainda não integralmente auditados por terceiros.

## 1. Enunciado

H=2n+1, N<=n<2N, W_n(t)=30v²(1-v)², v=(t-n²)/H na janela aberta, A(t)=sum_{d|t,d<=n} lambda(d) log(t/d²). Escreva t=a²B, B squarefree, omega(B) par >=2; sejam p<q os dois menores primos de B. E_{p,q;Q}(n) é a soma W_n(t) A(t) sobre os inteiros desse par e (t,Q)=1. Ponha L=log N.

Existem beta>0 e C absolutos tais que, para todo A0>0 fixo, uniformemente em todos os primoriais Q (inclusive Q=1 e Q móvel), e quaisquer reais 1<=Z1<=Z2<=N^beta,

    (1/H) sum_{Z1<p<=Z2,q>p} |E_{p,q;Q}(n)|
         <= C/L sum_{Z1<p<=Z2} log p/p + O_{A0}(L^(-A0)).    (1)

A mesma prova vale se nos restringirmos a a=1 (versão squarefree), não por retirar termos de uma soma assinada. Não se afirma que (1) valha para qualquer seleção dos inteiros dentro de cada par, para módulos não primoriais, ou para um setor isolado omega(B)=r na faixa das duas âncoras pequenas.

Em particular, por Mertens ponderado,

    (1/H) sum_{Z1<p<=Z2,q>p} |E_{p,q;Q}(n)|
         << (log(Z2/Z1)+1)/log N.                            (2)

Para Z1=1, Z2=N^c e 0<c<=beta fixo o limsup é O(c), sem o fator logarítmico de 121. Além disso (1) dá uma taxa uniforme para cortes móveis, inclusive O(loglog N/log N) para Z2=(log N)^K, K fixo. A versão em banda (1) é mais forte do que um resultado apenas para prefixos. O termo O_{A0} é aditivo, não uma estimativa relativa uniforme para bandas vazias ou arbitrariamente estreitas. Não significa cancelamento o(H) para c fixo positivo.

## 2. A estimativa local que já estava na prova da etapa 108

Fixe beta positivo suficientemente pequeno uma vez por todas: beta<=c0 da 108, beta<=10^-5, com c0 escolhido de modo que todos os parâmetros do crivo graduado sejam admissíveis. Ponha Y=N^beta. Para qualquer seleção de pares p<q<=Y, a prova da 108, seção 4, ANTES de somar em p, fornece a cota

    (1/H) sum_{(p,q) na seleção} |E_{p,q;Q}(n)|
       << sum_{(p,q) na seleção}
            (log p)/(p q log q) exp(-b L/log q)
           + O_{A0}(L^(-A0)),                               (3)

com b>0 absoluto. Não é lícito deduzir (3) somente do enunciado global da 108; relemos o argumento por camada e tripla. Ele dá, para h comprimento de um supernível do kernel e s nível do trapézio,

    << h (log(pq)-s)/(pq a²) V(q) exp(-b L/log q),
    V(q)=prod_{r<=q}(1-1/r)^2 << 1/log² q.

Integre s de 0 a 2log p: integral (log(pq)-s) =2log p log q. Integre os superníveis de W: integral h=H. Some as triplas a=guv pelo majorante convergente sum (guv)^-2<=zeta(2)^3. O erro principal positivo fica precisamente com o fator log p/p de (3); não há razão para substituí-lo imediatamente pela soma sobre TODOS os p<q. O fator lambda(g) e a projeção por troca U,V são mantidos até a aplicação da desigualdade triangular, como em 108. Usamos aqui até a versão exponencial mais fraca de 108, não o reforço fatorial da 121.

Justificativa da taxa no resto: os erros de discrepância agregados em 108 custam N^(.99+2c0+delta0+delta+eta+o(1)), onde delta0=10^-5, delta=eta=10^-4, c0<=eta/8. As caudas dos quadrados truncados custam N^(1-delta0+o(1)) e N^(1-delta+o(1)), por contagem de múltiplos de quadrados, incluindo multiplicidades divisoras N^o(1); até mesmo cobrar N^(2c0) na segunda cauda preserva economia. Congelamentos de fronteiras e integração das camadas são absorvidos nos mesmos orçamentos. A parte assinada dos principais usa a soma harmônica de Liouville, com economia logarítmica arbitrária pelo TNP para Möbius e a convolução lambda=mu*1_square; os fatores logarítmicos das expansões são fixos, portanto escolher a economia suficientemente grande dá O_{A0}(H L^-A0). Nenhum resto é multiplicado por um novo número de bandas: todos já foram majorados somando a faixa inteira p<q<=Y. A estimativa é uma dedução das provas internas, não uma nova validação independente da discrepância 105–108.

Uniformidade em Q primorial: seja z o último primo de Q, ou z=1 para Q=1. Na bijeção de 108 vale exatamente

    (t,Q)=1  <=>  p>z e (a,Q)=1.

Isso porque todos os fatores de B, exceto p,q, são >q. Se p>z, os filtros em U1,V1 e em g não adquirem novas condições analíticas que dependam de Q. Exigir (a,Q)=1 apenas retira triplas das somas de majorantes positivas. Se p<=z, a contribuição é zero. A condição vale também para a paridade ímpar que é anulada pelo projetor. A prova de 108 portanto não usa nenhuma estimativa cujo parâmetro dependa de z ou do tamanho de Q. Isso justifica a extensão do primorial fixo ao móvel, e não uma aplicação indevida de um limite com constante dependente do módulo. Para a=1, refaça a restrição nas triplas antes da estimação (ou use 107): não subtraia uma contribuição repetida desconhecida de uma cota assinada.

## 3. Soma da segunda âncora com o primeiro momento preservado

Escreva P=sum_{Z1<p<=Z2} log p/p. No principal de (3), use apenas sum_{Z1<p<=Z2,p<q} log p/p<=P. Obtemos

    P sum_{q<=Y} exp(-b L/log q)/(q log q).

A última soma é O(1/L). Com efeito, divida q em blocos

    exp(beta L/2^(j+1)) < q <= exp(beta L/2^j), j>=0.

A soma de 1/q em cada bloco é O(1), uniformemente em j,N, por Chebyshev e soma parcial (ou Mertens); o último bloco que contém primos pequenos tem igualmente massa limitada. Em cada bloco

    L/log q <= 2^(j+1)/beta,
    exp(-b L/log q) <= exp(-b 2^j/beta).

Assim

    L sum_{q<=Y} exp(-b L/log q)/(q log q)
       << sum_{j>=0} (2^(j+1)/beta) exp(-b 2^j/beta) < infinito.

Beta e b são FIXOS absolutos. Não é necessário otimizá-los em função de Z1,Z2 ou de c. Combinando com (3) provamos (1) para q<=Y. Isso explica exatamente onde a etapa 121 perdeu a linearidade: somou primeiro p<q sem preservar a restrição da primeira âncora, e depois precisou escolher beta em função de c para compensar esse descarte. A integrabilidade em log q/L permite evitar essa escolha. A economia não depende de trocar indevidamente duas ordens de limite.

## 4. Região mista e a taxa uniforme

Para q>Y, reutilizamos a prova elementar de 109(6) com beta FIXO. O argumento inclui todos os núcleos pares, inclusive semiprimos e repetidos. Descarte a>N^eps, eps=10^-5, por contagem de quadrados e cota divisora: O(N^(1-eps+o(1))+N^(2/3+o(1))) antes de dividir por H. Para o restante escreva t=a²p v, P^-(v)>Y. Como t<=4N², omega(B)<=1+3/beta para N grande, e

    |A(t)| <= 2^(3/beta) d(a²) log p

(aumente a constante absoluta se necessário). Relaxando restrições apenas no majorante positivo, use o crivo Selberg em v de nível floor(Y), seção 3 da 109:

    sum_{v:P^-(v)>Y} W_n(a²pv)
        <= H/(a²p G(floor Y)) + O(Y²),
    G(D)=sum_{e<=D} mu²(e)/phi(e)=log D+O(1).

Some sobre a<=N^eps e a faixa Z1<p<=Z2. A série sum d(a²)/a² converge; G(floor Y)>>beta L. O erro agregado é O_beta(N^(eps+3beta+o(1))) (Z2<=Y), e a cauda anterior também tem economia de potência. Logo

    (1/H) sum_{Z1<p<=Z2,q>Y}|E_{p,q;Q}(n)|
       <<_beta P/L + O_{A0}(L^-A0).

O argumento vale para qualquer Q nessa região positiva, e para a=1 isoladamente. Não precisamos do crivo de duas testemunhas mais forte de 121 porque beta é fixo; a constante 2^(3/beta) é enorme mas independente de c. Não se reivindicam constantes úteis numericamente nem limiar efetivo. Juntar as duas regiões prova (1).

Para (2) use sum_{p<=x}log p/p=log x+O(1) para x>=2, estendido a x>=1 com constante. A eq.(1.4) do fac-símile de Selberg traz aparentemente denominador x em vez de p; para não depender dessa gralha, deduza a forma correta de log(floor(x)!)=sum_{p^k<=x} log p floor(x/p^k), Chebyshev, Stirling e convergência da série sobre k>=2. A soma em banda é <=log(Z2/Z1)+O(1), não log Z2.

## 5. Consequência pontual para a escolha primorial

Se Q_z=prod_{p<=z}p, z<=N^beta, a versão squarefree fornece, escrevendo E^sf_{p,q;Q} para os mesmos pares com a=1,

    (1/H) sum_{p<q}|E^sf_{p,q;Q_z}-E^sf_{p,q;1}|
       << (1+log z)/log N.

Isto é uma comparação em soma de módulos POR PAR, pois a máscara primorial no núcleo sf é exatamente um corte em p, e não apenas uma diferença de somas totais como em 119. Vale para z móvel e para a diferença entre dois primoriais com z1<=z2<=N^beta, com log(z2/z1)+1. Para o primorial ótimo da etapa 122, z~D log n, o custo por par é O(loglog n/log n). Acrescentar o orçamento absoluto dos repetidos de 122, O(H/log n), permite trocar E_{Q_*} pela soma squarefree com Q=1 na NORMA l1 sobre âncoras, com esse mesmo custo. Não se compara E_{Q_*} a E_1 com repetidos: o orçamento absoluto de 122 não vale como o(H) para Q=1. Não houve melhoria de R_Q, a soma separada de quadrados próprios, nesta rodada.

A nova cota é adequada para eliminar bandas pequenas com custo linear, mas a constante não é suficientemente efetivada para retirar uma parcela macroscópica fixada a priori com orçamento explícito 0.4H. O setor de âncoras ambas grandes continua essencialmente sem controle pontual decisivo.

## 6. Testes e fontes

Código linear_anchor_band_test.js. O corpo run foi executado em V8 duas vezes, sendo a segunda imediatamente antes da publicação do mesmo texto. Crivo SPF até 10^6; 74 janelas n=50,63,...,999, oito primoriais. Testamos a equivalência de máscara por núcleo e quadrado, a projeção por par, as somas de módulos em bandas e a comparação entre máscaras sf. O peso de log p é substituído por comprimento binário para aritmética BigInt exata; o corte de divisores continua físico d<=n, e não se verifica sinal real de A por essa proxy. O numerador de W tem denominador H^4 comum em cada janela. Essas identidades de máscara valem independentemente do peso escolhido. A segunda parte testa a soma dupla positiva de (3) e sua separação por prefixos e blocos em ponto flutuante, com parâmetros beta=.3, b=.4 ARTIFICIAIS, L de 8 a 40, para tornar visíveis as somas; não são valores efetivados para as constantes da demonstração. A cota assintótica, o lema recíproco e o TNP não são certificados por esses testes.

Saída efetiva:
{
  "cases": 38695,
  "repeat": 14997,
  "maskChecks": 309560,
  "divisorChecks": 541696,
  "projectionChecks": 244951,
  "bandChecks": 3552,
  "shellChecks": 32,
  "weightedChecks": 42,
  "prefixChecks": 101898,
  "maxRel": 0.640612557995265,
  "rows": [
    {
      "L": 8,
      "S": 0.5183162437490257,
      "envelope": 2.236466892007387,
      "ratios": [
        0.4612656530770287,
        0.331220960215092,
        0.2122382290509786,
        0.07142374979543643,
        0.016107781028082406,
        0
      ]
    },
    {
      "L": 12,
      "S": 0.5029834641783381,
      "envelope": 1.500002988574775,
      "ratios": [
        0.4944747445822189,
        0.4403081988415205,
        0.3799420091697657,
        0.2646340343727397,
        0.15839101073340087,
        0.06584361168623869
      ]
    },
    {
      "L": 16,
      "S": 0.5544349196303469,
      "envelope": 2.343754669648086,
      "ratios": [
        0.5533069023419467,
        0.5321806751921347,
        0.5032258898212362,
        0.43203633509956524,
        0.3560123383151509,
        0.23607057518927424
      ]
    },
    {
      "L": 20,
      "S": 0.5807620257279656,
      "envelope": 1.7505580849250957,
      "ratios": [
        0.580621828774503,
        0.5724810783832205,
        0.5588160164423349,
        0.5167710298750887,
        0.4652002259550178,
        0.37325502980144293
      ]
    },
    {
      "L": 24,
      "S": 0.602361147182952,
      "envelope": 1.898233353296987,
      "ratios": [
        0.60234441962166,
        0.599185760378629,
        0.5927709056131085,
        0.5684856481265718,
        0.5345585383005526,
        0.4664284978787666
      ]
    },
    {
      "L": 32,
      "S": 0.6270041207224555,
      "envelope": 2.344790629698883,
      "ratios": [
        0.6270039002283524,
        0.6265127222031528,
        0.6251110827449315,
        0.6172400659385139,
        0.6032748862341929,
        0.5679725001445028
      ]
    },
    {
      "L": 40,
      "S": 0.6406125607200461,
      "envelope": 1.928400888022296,
      "ratios": [
        0.640612557995265,
        0.6405342927444115,
        0.6402312818996959,
        0.6377139517173624,
        0.632160214151993,
        0.6146163196544566
      ]
    }
  ]
}

Fontes primárias consultadas e páginas visualizadas:
- A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305, eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf . A gralha de (1.4) foi contornada como acima.
- B. Green e T. Tao, Quadratic uniformity of the Möbius function, AIF 58 (2008), p.1876, Lema 4.1 (identidade de Vaughan), https://www.numdam.org/article/AIF_2008__58_6_1863_0.pdf . Contexto da entrada de 105; não atribuímos o lema recíproco específico a esses autores.
- H. L. Montgomery e R. C. Vaughan, The large sieve, Mathematika 20 (1973), p.121, Teorema 2, https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf . Contexto do controle de intervalos e da seção semiprima de 109; o crivo para cofatores de (4) é derivado internamente em 84/109.

Decisão: preservar a massa ponderada da primeira âncora antes de integrar a segunda. A melhora de quase linear para linear, a uniformidade em bandas móveis e em primoriais resultam de uma dedução sem RH, dependente dos lemas internos assinados ainda sem revisão independente. Nenhuma reivindicação de novidade científica, certificação Lean, demonstração de Legendre ou RH. Não se obteve E_Q/H<2 nem melhora de R_Q. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
