# Etapa 132 — Inclinação subcrítica, frequência fixa por setor e fronteira absoluta

14/12/2026. HEAD inicial 7527a1b51b6d6b08c35770f3598163a125364c4b (131), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 122,123,128–131. Resultado pontual incondicional: controle absoluto de A exato por cardinalidade fixa, aproximação de banda independente de n por setor e descarte absoluto de pequenas potências primas ímpares em cada setor. Não é controle uniforme da soma de TODOS os setores nem demonstração de Legendre.

## 1. Inclinação abaixo de 1

Notação 131: L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H, r=r(t)=# {p: v_p(t) ímpar}. Trabalhamos na janela aberta, lambda(t)=1, r par >=2. P_t(u)=prod_{p^e||t} sum_{j=0}^e (-1)^j exp(iu(e-2j)log p/L). A(t)=-(L/pi) integral_0^infty P_t(u)du/u², pela identidade de |x| e complementação da 131. Como sqrt(t) está estritamente entre n e n+1, o corte d<=n é exatamente x_d>0. P_t real, ordem de anulação >=r. Não há quadrado perfeito interno.

A novidade é permitir 0<eta<=1, inclusive dependente de u, mantendo constante ABSOLUTA no crivo. f(p^e)=eta^[e ímpar] |P_{p^e}(u)| <= e+1; f(m)<=tau(m), f(p^e)<=2^e. Logo Shiu, q=1, alfa=1/3, tem parâmetros uniformes em n,u,eta. Na faixa u>=1, f(p)=2eta|sin(u log p/L)|. A 131(1), que foi relida, implica para todo u>=1

    sum_{p<=n²}|sin(u log p/L)|/p <= (2/pi) log(2+u)+C.      (1)

De fato, para u<=L é imediato; para u>=L ponha w=u/L>=1, a=2/pi: 2(1-a)loglog(2+w)<=a log w+O(1), pois loglog cresce mais lentamente que log. Relembre a prova de 131: para w<=1, soma parcial via PNT quantitativo de Johnston–Yang e integral periódica de |sin|, de média a; para w>=1 corte em log p=C0(log(2+w))², pague Mertens abaixo do corte, e use o PNT acima (derivada da função de teste limitada por (1+w)/p²). A integral do erro do PNT acima do corte é O(1) uniformemente com C0 suficientemente grande; a contribuição abaixo é no máximo log(C0(log(2+w))²)+O(1). Não se supõe PNT em intervalo curto.

Portanto, para u>=1,

    (L/H) sum W(t) eta^r |P_t(u)| <= C (2+u)^(4eta/pi).      (2)

C não depende de eta em (0,1]. A soma pode ser sobre qualquer subconjunto ou máscara Q, porque a majorante é positiva. Para u<=1, use g(p^e)=(e+1)min(3,e log p/L) se e ímpar, e e+1 caso contrário, e a desigualdade |P_t(u)|<=u^r g(t). Uniformidade de g segue de g(m)<=tau(m)^(1+log_2 3); a soma recíproca g(p)/p=O(1) por Mertens ponderado. Assim (L/H)sum W eta^r|P|<=C u² no setor par não quadrado. Não usamos a estimativa assinada 105–108.

## 2. Cota absoluta subcrítica e erro de banda

Escreva d=4eta/pi. Para 0<eta<pi/4, integre (2) com u^-2 e a cota baixa:

    (1/H) sum W(t) eta^r |A(t)| <= C/(1-d).                 (3)

C absoluto, sem depender de eta. Tonelli é legítimo na majorante positiva e a integral converge pois d<1. Em particular, cada setor j par >=2 satisfaz a cota absoluta uniforme O(j(4/pi)^j), escolhendo eta=(pi/4)(1-1/j), já que (1-1/j)^(-j)<=4. Não se conclui que a soma sobre j seja limitada.

Para T>=2, defina B_T(t)=-(L/pi) integral_0^T P_t(u)du/u². Pode-se substituir B_T por A^0 da 128 (k fixo), cujo erro de multiplicador é O_k(min(1,(u/T)^2)) pela 131. Para ambas as escolhas,

    (1/H) sum W eta^r |A-B_T| <= C T^(d-1)/(1-d),          (4)

com constante dependente de k apenas se usado A^0. Para corte duro é só a integral acima de T; para A^0 integre também [0,1] (O_k(T^-2)) e [1,T] (O_k(T^(d-1)/(d+1))). Assim com eta=pi/8 e r<=R, o erro absoluto normalizado é O((8/pi)^R T^-1/2). Se R<= log T/(4 log(8/pi)), é O(T^-1/4), uniformemente em n. Isto permite banda escolhida antes de n para qualquer número FIXO de setores, mesmo sem rugosidade; permite ainda R crescendo logaritmicamente com T. Não confundir com a aproximação global da 131, que trata todos os setores e exige banda superlogarítmica.

Uma versão mais forte para j fixo: escolha eta=1/log(2+u) em (2), admissível para u>=1, e extraia somente o coeficiente de cardinalidade j por positividade. Obtemos

    (L/H) sum_{r=j} W |P_t(u)| <= C [log(2+u)]^j, u>=1.    (5)

Na faixa baixa, o mesmo argumento com g dá O(u^j). Integrando (5) acima de T, substitua u=Tv; log(2+Tv)<=log(2+T)+log v para v>=1 e int_1^infty (1+log v)^j dv/v²<infty. Para A^0, a faixa intermediária é limitada por T^-2 int_1^T log(2+u)^j du. Logo

    (1/H) sum_{r=j} W|A-B_T| <<_j [log(2+T)]^j/T,          (6)

também para A^0 com constante dependendo de k. Todos os resultados são válidos para repetidos e subconjuntos arbitrários. (3) é uma cota de A EXATO, não apenas de sua projeção. (6) não afirma que a constante seja uniforme em j.

## 3. Fronteira absoluta de potências primas pequenas por setor exato

Fixe 0<c<=1/4, j par >=2. Restrinja aos t com pelo menos uma testemunha p^e||t, e ímpar, p^e<=n^c. Mostramos

    (1/H) sum_{r=j, existe testemunha} W(t)|A(t)|
           <<_j c [log(2/c)]^j.                           (7)

Não é estimativa assinada por par de âncoras da 123, que tem taxa linear melhor mas depende das entradas internas de discrepância assinada. (7) controla a soma dos módulos dos próprios termos, inclusive qualquer seleção de sinais, módulo ou subconjunto. Não vale com a condição p<=n^c sem restringir p^e para repetidos; para squarefree é simplesmente a primeira âncora.

Para provar, separe a testemunha t=p^e m, gcd(p,m)=1, r(m)=j-1. Pela multiplicatividade, |P_t|=|P_{p^e}||P_m|; relaxe a coprimalidade apenas na majorante positiva. Use Shiu no intervalo x=n²/p^e, y=H/p^e, y>=x^(1/3) para n grande, log x comparável a L. Todas as somas sobre primos do crivo são majoradas pelas anteriores até n²; W<=30/16. Para u>=1, a extração de r(m)=j-1 pela mesma eta de (5) dá

    (L/H) sum_{r=j, testemunha} W |P_t(u)|
       << [log(2+u)]^(j-1)
          sum_{p^e<=n^c,e ímpar} |P_{p^e}(u)|/p^e.        (8)

A desigualdade usa soma sobre TODAS as testemunhas, que pode sobrecontar t mas nunca subcontar. Não se usa a paridade de m para Shiu. Com F(x)=x para 0<=x<=1 e F(x)=1+log x para x>=1, a última soma é O(F(cu)). De fato |P_{p^e}|<=(e+1)min(1,u e log p/L) para e ímpar. Para e>=3, a série sum (e+1)/p^e converge e o fator min é <=min(1,cu). Para e=1 e cu<=1, sum log p/p até n^c é O(cL) quando n^c>=2 (caso contrário vazio). Para cu>=1, divida em p<=exp(L/u) e acima; a primeira soma é O(1) por Mertens ponderado (vazia se o corte<2); a segunda é O(1+log(cu)) por Mertens recíproco. Se L/u<log 2, use a soma recíproca total até n^c, com log(cL)<=log(cu)+O(1), quando não vazia. Todos os termos estão bem definidos mesmo para c móvel ou n^c<2.

Para u<=1, use g e u^j na soma inteira e na janela escalada. A soma sobre testemunhas de g(p^e)/p^e é O(c), pelo argumento ponderado para p e a série convergente para e>=3. Portanto a majorante de (8) nessa faixa é O(c u^j).

Integre: [0,1] custa O(c/(j-1)); [1,1/c] custa O(c int_1^(1/c) log(2+u)^(j-1) du/u)=O_j(c log(2/c)^j). Na última faixa substitua u=v/c, v>=1; int_1^infty (1+log v)^j dv/v² é finita, dando O_j(c log(2/c)^(j-1)). Isto prova (7) uniformemente em n,c,Q. Para squarefree e primorial Q_z, z<=n^(1/4), tome c=log z/L (z>=2). Em particular, z~D log n dá por setor j fixo

    (1/H) sum_{r=j,sf,(t,Q_z)>1} W|A|
          <<_{j,D} (loglog n)^(j+1)/log n = o(1).          (9)

A 123 tem taxa melhor de O(loglog n/log n) para a norma POR PAR de somas assinadas, mas não permite eliminar seleções arbitrárias de termos de um setor. (9) fornece esse controle mais forte em tipo de norma, não em taxa, sem a entrada assinada 105–108. Não se estende (9) a j arbitrariamente crescente sem controlar a constante. Não se usa (7) para eliminar primos de expoente par, nem para quadrados próprios R_Q.

## 4. Fontes, verificações e decisão

Fontes primárias conferidas nesta rodada, inclusive imagens das páginas: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (teorema de Shiu, observação b de uniformidade); Johnston–Yang, Some explicit estimates for the error term in the prime number theorem, arXiv:2204.01980v2, p.2, Cor.1.3, https://arxiv.org/pdf/2204.01980 (PNT incondicional). Mertens ponderado/recíproco seguem por soma parcial do PNT, sem uso de RH. As deduções são do caderno, não reivindicação de prioridade científica.

Código subcritical_sector_frequency_test.js: executado duas vezes em V8. Fatoração por divisão de teste, enumerando todos os inteiros das seis janelas; comparação da fase multiplicativa com soma de divisores; desigualdades finitas de extração por eta e sobrecontagem por testemunhas; quadratura de ponto médio para corte duro T=8,32,128 em uma subamostra determinística, comparada ao A físico e à cota individual elementar L tau(t)/(pi T). c=.5 é testado somente na identidade de sobrecontagem, fora da faixa da prova analítica. As fases e pesos usam ponto flutuante, não aritmética certificada; as desigualdades finitas testadas não validam constantes de Shiu ou taxas assintóticas. As linhas por cardinalidade são descritivas, não limites. Saída efetiva:

```json
{
  "cases": 1995,
  "repeated": 742,
  "phaseChecks": 13965,
  "tiltChecks": 420,
  "tagChecks": 252,
  "integrals": 357,
  "maxPhaseError": 2.6201263381153694e-13,
  "maxTailRatio": 0.20680731784671627,
  "rows": [
    {
      "n": 32,
      "counts": [
        [
          2,
          26,
          1.2324557710004758
        ]
      ]
    },
    {
      "n": 64,
      "counts": [
        [
          2,
          57,
          1.5568954298504512
        ],
        [
          4,
          8,
          0.0631030615278354
        ]
      ]
    },
    {
      "n": 128,
      "counts": [
        [
          2,
          111,
          1.6837196503154697
        ],
        [
          4,
          22,
          0.15148268945702098
        ]
      ]
    },
    {
      "n": 256,
      "counts": [
        [
          2,
          196,
          1.5962592099641906
        ],
        [
          4,
          56,
          0.20850664148328357
        ]
      ]
    },
    {
      "n": 512,
      "counts": [
        [
          2,
          372,
          1.6991506976330248
        ],
        [
          4,
          132,
          0.20669014943058198
        ]
      ]
    },
    {
      "n": 1024,
      "counts": [
        [
          2,
          691,
          1.7834580417637351
        ],
        [
          4,
          320,
          0.2827411756146563
        ],
        [
          6,
          4,
          0.008121720722604052
        ]
      ]
    }
  ]
}
```

Decisão: usar eta subcrítico para controlar A exato em setores fixos, em vez de fazer crescer T com n indiscriminadamente. Obstrução: eta<pi/4<1, então (3) não permite retirar o peso em todos os setores; (6) e (7) não substituem a cauda global da 131. A região de baixa cardinalidade pode ser estudada sem banda móvel nem rugosidade; falta cota numérica decisiva para E_Q/H<2 e controle de R_Q. Sem Lean, revisão independente ou prova de Legendre/RH. Sem force, merge, PR upstream ou build remoto solicitado.
