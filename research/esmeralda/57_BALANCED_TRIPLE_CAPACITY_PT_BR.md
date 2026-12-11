# Etapa 57 — Capacidade macroscópica exata dos triplos equilibrados

11/12/2026. Base d55bb51b4375402c07b84342d8b4f562b4848ca8, HEAD da branch confirmado; lidas Etapas 55–56. Novo diagnóstico incondicional para a direção proposta na 56. Não é uma estimativa pontual do resíduo E_Q.

## 1. Teorema (kernel uniforme)

Para n>=2, I_n=(n²,(n+1)²), defina C(n)=#primos em I_n e T_c(n)=#t=pqr em I_n, p<q<r primos, p>n^c, r<pq, c>=0 fixo. Pela Etapa 56, A0(t)=-2 nestes triplos e zero nos demais triplos distintos. A capacidade negativa K_3(n)=2T_c(n) é a contribuição ao K daquela etapa para W=1 no interior.

Para 0<=c<2/3, quando N tende ao infinito,

    sum_{N<=n<2N} 2T_c(n) / sum_{N<=n<2N} C(n) -> 2 I(c/2),

onde, com a=c/2,

    I(a)= integral_{a<=u<=v<=w<=1/2, u+v+w=1} du dv/(u v w).
    I(0)=pi²/12.

Em particular, para todo 0<=c<=1/4, 2 I(c/2)>1. Portanto uma cota K_3(n)<= (1-delta) C(n) uniforme em n, com delta>0, é falsa nesse modelo uniforme, inclusive para os pequenos expoentes da Etapa 48. Em cada bloco diádico suficientemente grande há ao menos uma janela K_3>C. Isso não garante a condição logarítmica simultânea da Etapa 56 nem afirma uma janela sem primos.

## 2. Demonstração via TNP, sem RH

Escreva X=N². As janelas particionam (X,4X), exceto quadrados, que não são primos nem produtos de três primos distintos. Para cada a>0 fixo, p>n^c equivale a um corte entre X^a e 4^a X^a. Usamos inicialmente p>X^a. Defina u=log p/log X, v=log q/log X, w0=1-u-v. Para p,q em região interior com a<u<v<w0<1/2, separada das fronteiras por epsilon>0, todo primo r em (X/(pq),4X/(pq)) satisfaz r>q e r<pq para X suficientemente grande (as condições são estritas por margens de expoentes). O TNP dá uniformemente

    #r = (3+o(1)) X/(pq w0 log X).

Uniformidade segue porque X/(pq)>=X^{a/2} na região, e o erro relativo do TNP tende uniformemente a zero quando o argumento mínimo tende a infinito. O TNP por somação parcial também dá, para 0<b<d fixos,

    sum_{X^b<p<=X^d} 1/p -> log(d/b).

Logo as medidas de reciprocidade de primos em coordenadas logarítmicas convergem fracamente para du/u em qualquer compacto afastado de 0; o produto das duas medidas converge para du dv/(uv). Somando a estimativa interior por aproximação retangular (a função 1/w0 é limitada e contínua ali), obtemos 3X/log X vezes a integral na região interior.

Para justificar as fronteiras: se uma tripla admissível existe, u>=a, v>=u, w0>=v-O(1/log X), w0<=1/2+O(1/log X) e w0>=a-O(1/log X). Para os pares (p,q) nessa região expandida, #r <= pi(4X/(pq)) <<_a X/(pq log X). As faixas de largura epsilon em torno das retas u=a, u=v, v=w0, w0=1/2 têm medida du dv/(uv) O_a(epsilon), pela densidade limitada no compacto. A mesma convergência por retângulos mostra que sua contribuição normalizada tem limsup O_a(epsilon). Isso também cobre a troca do corte p>X^a pelo corte p>n^c, que difere só numa faixa O(1/log X). Primeiro X->infinito, depois epsilon->0. O denominador é (3+o(1))X/log X pelo TNP, provando a razão para c>0.

Para c=0, controlar p<=X^a, a fixo pequeno (a<=1/8). Como r<sqrt(t)<=2sqrt X, temos sqrt X/(2p)<=q<=2sqrt X. Além disso 4X/(pq)>=r>=sqrt(X/p), logo o limite superior de contagem de r é O(X/(pq log X)). Pelo limite superior pi(y)<<y/log y e somação parcial, uniformemente nesse intervalo,

    sum_{sqrt X/(2p)<=q<=2sqrt X} 1/q << (1+log p)/log X.

Por exemplo, a integral de 1/(s log s) nesse intervalo é O(log(4p)/log X), e o termo de extremidade é O(1/log X). Somando sobre p, o TNP ou seu limite superior por somação parcial dá sum_{p<=X^a} (1+log p)/p << 1+a log X+log log X. Portanto a cauda de pequenos p é O((a+o(1))X/log X), com constante absoluta para a<=1/8. Fazendo a->0 após X->infinito obtemos o caso c=0. Não usamos TNP em intervalos curtos: os intervalos para r têm razão fixa 4 no interior, e o tratamento de borda usa apenas uma majorante global.

## 3. Avaliação exata da integral e limiar

Integrando primeiro pela menor coordenada u para w fixo (1/3<=w<=1/2, 1-2w<=u<=(1-w)/2), obtemos

    I(0)= integral_{1/3}^{1/2} log(w/(1-2w)) dw/[w(1-w)].

Com y=1/w-2, resulta integral_0^1 (-log y)/(1+y) dy = sum_{k>=1} (-1)^(k-1)/k² = pi²/12. A integração termo a termo é legítima porque a soma das integrais absolutas é zeta(2)<infinito. Alternativamente, integrando v primeiro para u fixo, o integrando de I(a)=integral_a^{1/3} f(u) du é

    f(u)=-log(1-2u)/(u(1-u))             se 0<u<=1/4,
    f(u)=log((1-2u)/u)/(u(1-u))          se 1/4<=u<=1/3.

f(0)=2 por continuidade. Para a<=1/8, -log(1-2u)<=2u/(1-2u), de modo que

    I(a)>= pi²/12 - 2 log(7/6) > 1/2.

A última desigualdade também segue de pi>3.14 e log(7/6)<1/6: para o limite necessário mais preciso, log(7/6)<=1/6-1/72+1/648 (série alternada), que dá I(a)>0.51. Logo para todo c<=1/4 o setor de três fatores, sozinho, tem capacidade macroscópica negativa superior à massa de contagem dos primos. No limite de c->0 a razão é zeta(2), aproximadamente 1.644934. Não é uma cota pontual nem uma afirmação de distribuição uniforme entre janelas.

## 4. Experimento executado

O corpo exato do arquivo balanced_triple_capacity_test.js foi executado duas vezes em V8. O crivo SPF vai até 4.194.304, 1.920 janelas, verificação exata por enumeração dos oito divisores de cada um dos 871.733 triplos distintos (produtos e quadrados inteiros <2^53). Contagens uniformes inteiras; kernel original w(v)=30v²(1-v)² em ponto flutuante, sem certificação de desigualdades próximas à igualdade. A integral numérica de Simpson não é prova da avaliação; concorda com a identidade analítica. Relatório integral:

```json
{
  "checked": 871733,
  "integral0": 0.8224670334241156,
  "results": [
    {
      "N": 128,
      "primes": 4642,
      "weightedPrimes": 4632.938837880998,
      "rows": [
        {
          "c": 0,
          "count": 2090,
          "weighted": 2083.976390394114,
          "windowsEnough": 26,
          "weightedWindowsEnough": 30,
          "ratio": 0.9004739336492891,
          "weightedRatio": 0.8996347516416935,
          "macroLimit": 1.6449340668482313
        },
        {
          "c": 0.125,
          "count": 2090,
          "weighted": 2083.976390394114,
          "windowsEnough": 26,
          "weightedWindowsEnough": 30,
          "ratio": 0.9004739336492891,
          "weightedRatio": 0.8996347516416935,
          "macroLimit": 1.378135501760117
        },
        {
          "c": 0.25,
          "count": 1453,
          "weighted": 1452.3750310520047,
          "windowsEnough": 0,
          "weightedWindowsEnough": 0,
          "ratio": 0.6260232658336924,
          "weightedRatio": 0.6269778565504605,
          "macroLimit": 1.0722001188144898
        },
        {
          "c": 0.5,
          "count": 373,
          "weighted": 395.5224194400634,
          "windowsEnough": 0,
          "weightedWindowsEnough": 0,
          "ratio": 0.16070659198621284,
          "weightedRatio": 0.1707436395257773,
          "macroLimit": 0.2944413539184831
        }
      ]
    },
    {
      "N": 256,
      "primes": 16458,
      "weightedPrimes": 16534.89178076047,
      "rows": [
        {
          "c": 0,
          "count": 8264,
          "weighted": 8350.336581589081,
          "windowsEnough": 129,
          "weightedWindowsEnough": 132,
          "ratio": 1.0042532506987483,
          "weightedRatio": 1.0100261546683111,
          "macroLimit": 1.6449340668482313
        },
        {
          "c": 0.125,
          "count": 7276,
          "weighted": 7295.469791318032,
          "windowsEnough": 32,
          "weightedWindowsEnough": 36,
          "ratio": 0.8841900595455098,
          "weightedRatio": 0.882433328025386,
          "macroLimit": 1.378135501760117
        },
        {
          "c": 0.25,
          "count": 6168,
          "weighted": 6241.861585395507,
          "windowsEnough": 2,
          "weightedWindowsEnough": 6,
          "ratio": 0.7495442945679912,
          "weightedRatio": 0.7549927351394413,
          "macroLimit": 1.0722001188144898
        },
        {
          "c": 0.5,
          "count": 1472,
          "weighted": 1509.846027361311,
          "windowsEnough": 0,
          "weightedWindowsEnough": 0,
          "ratio": 0.17887957224450116,
          "weightedRatio": 0.18262545015482046,
          "macroLimit": 0.2944413539184831
        }
      ]
    },
    {
      "N": 512,
      "primes": 59025,
      "weightedPrimes": 59080.614036079445,
      "rows": [
        {
          "c": 0,
          "count": 31684,
          "weighted": 31683.080269550785,
          "windowsEnough": 424,
          "weightedWindowsEnough": 395,
          "ratio": 1.0735789919525625,
          "weightedRatio": 1.0725372708618943,
          "macroLimit": 1.6449340668482313
        },
        {
          "c": 0.125,
          "count": 28488,
          "weighted": 28374.736565266932,
          "windowsEnough": 175,
          "weightedWindowsEnough": 149,
          "ratio": 0.9652858958068615,
          "weightedRatio": 0.9605430487888633,
          "macroLimit": 1.378135501760117
        },
        {
          "c": 0.25,
          "count": 22078,
          "weighted": 22126.781645121333,
          "windowsEnough": 1,
          "weightedWindowsEnough": 5,
          "ratio": 0.7480897924608216,
          "weightedRatio": 0.7490369558992367,
          "macroLimit": 1.0722001188144898
        },
        {
          "c": 0.5,
          "count": 6253,
          "weighted": 6360.452221556436,
          "windowsEnough": 0,
          "weightedWindowsEnough": 0,
          "ratio": 0.21187632359169845,
          "weightedRatio": 0.21531435735154086,
          "macroLimit": 0.2944413539184831
        }
      ]
    },
    {
      "N": 1024,
      "primes": 213922,
      "weightedPrimes": 214141.16857283056,
      "rows": [
        {
          "c": 0,
          "count": 122291,
          "weighted": 122579.17725395941,
          "windowsEnough": 1012,
          "weightedWindowsEnough": 988,
          "ratio": 1.143323267359131,
          "weightedRatio": 1.144844572119439,
          "macroLimit": 1.6449340668482313
        },
        {
          "c": 0.125,
          "count": 111526,
          "weighted": 111456.75027128602,
          "windowsEnough": 762,
          "weightedWindowsEnough": 721,
          "ratio": 1.0426791073381887,
          "weightedRatio": 1.0409651821189065,
          "macroLimit": 1.378135501760117
        },
        {
          "c": 0.25,
          "count": 88215,
          "weighted": 88522.23960776697,
          "windowsEnough": 0,
          "weightedWindowsEnough": 6,
          "ratio": 0.8247398584530811,
          "weightedRatio": 0.826765261418288,
          "macroLimit": 1.0722001188144898
        },
        {
          "c": 0.5,
          "count": 25108,
          "weighted": 25280.30615022344,
          "windowsEnough": 0,
          "weightedWindowsEnough": 0,
          "ratio": 0.23473976496106058,
          "weightedRatio": 0.23610879046478608,
          "macroLimit": 0.2944413539184831
        }
      ]
    }
  ]
}
```

No bloco N=1024, para c=1/8, K3/C agregado uniforme = 1.042679..., e para o kernel original a razão agregada experimental é 1.040965...; 762/1024 janelas uniformes e 721/1024 ponderadas satisfazem K3>=C (inclui igualdade). Para c=1/4, o limite uniforme é aproximadamente 1.0722, mas a razão finita é 0.82474. Não usar os dados finitos para afirmar convergência no kernel original.

## 5. Decisão e limites

A proposta de controlar o setor de triplos por uma majorante de contagem universal inferior à massa dos primos falha já no agregado uniforme. O resultado não refuta a rota completa nem a possibilidade de K3<C em janelas específicas. A prova assintótica não foi estendida ao kernel suave original, que oscila de janela em janela na escala sqrt X. Para o kernel original há somente as medições acima. Não se inferem frequências assintóticas, a condição logarítmica simultânea, nem nova cota decisiva de E_Q. A próxima direção útil é investigar informação conjunta por cofator longo, não simplesmente eliminar a capacidade negativa dos triplos por uma desigualdade uniforme. Sem reivindicação de originalidade, revisão independente ou Lean.

Fonte primária contextual consultada: Kaisa Matomäki, Almost primes in almost all very short intervals, J. London Math. Soc. 106 (2022), 1061–1097, DOI 10.1112/jlms.12592, https://doi.org/10.1112/jlms.12592, introdução e Teorema 1.1 (artigo HTML). Distingue P_k e E_k e a barreira de paridade; não é a fonte da integral ou da demonstração acima, que usa apenas o teorema clássico dos números primos. Legendre e RH continuam em aberto. Sem merge, PR, build remoto ou despesas solicitadas. Commit [skip ci].
