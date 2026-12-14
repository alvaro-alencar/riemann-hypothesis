# Etapa 133 — Redução EXATA dos quadrados por setor e localização física do erro

14/12/2026. HEAD inicial 7837070aea57614bad36601b7e5143291880621f (132); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35,116,122,130–132. A 130 só reduz o núcleo com banda moderada; a 122 descarta repetidos superiores em bloco sob primorial com taxa 1/log n. Aqui obtemos redução do coeficiente EXATO por setor fixo inclusive Q=1, e melhor taxa de descarte por setor sob primorial. Não se reivindica prioridade científica.

## 1. Enunciados pontuais incondicionais

Notação 130–132: n>=3, L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H, janela aberta. t=a²b, b squarefree (não se exige coprimalidade), j=omega(b) fixo par >=2. Defina A(s)=sum_{d|s,d<sqrt(s)} lambda(d) log(s/d²) para s não quadrado de paridade par. Assim A(t) coincide com o corte d<=n. Para b, o corte é sqrt(b), NÃO n. Escreva D(a)=tau(a²), m(a,b)=prod_{p^h||a,p|b}(h+1). Defina

    M_j(Q)=H^-1 sum_{r(t)=j,a>=2,(t,Q)=1} W(t)|A(t)|,
    F_j(Q)=H^-1 sum_{r(t)=j,(t,Q)=1} W(t)|A(t)-m(a,b) A(b)|.

Demonstramos, uniformemente em Q arbitrário, inclusive adaptativo, e em subconjuntos da janela,

    M_j(Q) <<_j sum_{a>=2,(a,Q)=1} D(a)/a² + O(n^(-1/20)),      (1)
    F_j(Q) <<_j sum_{2<=a<=n^.1,(a,Q)=1} D(a)/a² *
                  delta_a log^j(2+1/delta_a) + O(n^(-1/20)),     (2)
    delta_a=log a/L.

Em particular F_j(1) <<_j log^j(2+L)/L + n^(-1/20) = o(1). Isto substitui A(t) por coeficiente do núcleo b em intervalos dilatados com multiplicidade correta, sem banda espectral. Não se substitui o núcleo por inteiro na mesma janela original. Para Q primorial até z>=2,

    M_j(Q) <<_j 1/(z log z)+n^(-1/20),
    F_j(Q) <<_j log^j(2+L)/(L z)+n^(-1/20).                      (3)

Para z~D0 log n, D0>0 fixo, o descarte dos repetidos do setor fixo j>=4 melhora de O(1/log n) (122, válida simultaneamente para todos superiores) a O_j(1/(log n loglog n)). Não se soma (3) em j variável: constantes não controladas. Para j=2 a taxa de descarte já foi obtida por outro método na 112; a redução EXATA (2) é a contribuição aqui. R_Q é uma soma distinta.

## 2. Fase e majorante de cada núcleo na janela escalada

Use P_s(u)=prod_{p^e||s} sum_{k=0}^e (-1)^k exp(iu(e-2k)log p/L), sempre com o MESMO L. Para s=t ou b, lambda(s)=1 e s não quadrado, complementação dá P_s real, sum lambda(d)=0, e a identidade de |x| dá

    A(s)=-(L/pi) int_0^infty P_s(u) du/u².

Convergência: P_s=O_s(u^j) na origem, limitado por tau(s) no infinito. Da 130, rederivando: para p^h||a, x=u log p/L, se p|b, agrupar expoentes consecutivos produz (2i sin x) R_p, R_p=sum_{k=0}^h exp(i(2h-4k)x); se p não divide b, R_p=sum_{k=0}^{2h}(-1)^k exp(i(2h-2k)x). Logo P_t=P_b R, R=prod R_p, sem dividir por senos. R_p reais e simétricos, |R_p|<=2h+1, R_p(0)=h+1 ou 1, R(0)=m. Pela desigualdade 1-cos y<=y²/2 e telescopagem,

    |R|<=D(a), |R-m|<=2D(a) min(1,(u delta_a)^2).           (4)

De fato o erro local <=2(2h+1)h²x², soma h²(log p)²<=(log a)²; a cota trivial é 2D(a). A multiplicidade dos fatores de expoente par em zero é 1, não 2h+1.

Para a<=n^.1, x0=n²/a², y=H/a², y>=x0^(1/3), y<x0 e log x0 comparável a L (n suficientemente grande). Aplicamos Shiu q=1 à função multiplicativa positiva ou nula, suportada em squarefree, f(p)=2eta min(1,u log p/L), f(p^e)=0 para e>=2, f(1)=1. Para u>=1, eta=1/log(2+u)<=1, crescimento f(p^e)<=2^e e f(k)<=tau(k) uniforme. Pela soma de Mertens ponderada e recíproca, cortando p em exp(L/u),

    sum_{p<=x0} f(p)/p <= 2eta(log(2+u)+O(1))=O(1).

Se o corte cai abaixo de 2 use Mertens total log L+O(1)<=log(2+u)+O(1); se acima de x0 use a cota ponderada. Essas formas seguem de soma parcial do PNT quantitativo global; não é preciso a média oscilatória da 131. Como |P_b|<=eta^(-j) f(b) para omega(b)=j, Shiu dá, com C absoluto,

    (L a²/H) sum_{b sf,omega(b)=j,n²<a²b<(n+1)²} W(a²b)|P_b(u)|
         <= C log^j(2+u), u>=1.                              (5)

Para 0<u<=1, use g(p)=min(6,2log p/L), g(p^e)=0 para e>=2. Nos b relevantes todos os primos têm log p/L<=3, logo |P_b|<=u^j g(b). A soma g(p)/p até x0 é O(1), g(k)<=tau(k)^(log_2 6), parâmetros uniformes. Shiu dá C u^j no lado direito de (5). A altura de W é <=30/16. As máscaras são retiradas apenas da soma não negativa sobre b, preservando (a,Q)=1.

## 3. Integração sem truncar e cauda grande

Aplique (5) e (4), integre u^-2. Para (1) a integral de u^(j-2) em [0,1] e de log^j(2+u)/u² em [1,infinito] é finita para cada j. Para (2), a integral com min(1,(u delta)^2) é O_j(delta log^j(2+1/delta)) para 0<delta<=.1: [0,1] custa O(delta²); [1,1/delta] custa no máximo delta²(1/delta)log^j(2+1/delta); acima de 1/delta escreva u=v/delta, v>=1 e use log(2+v/delta)<=log(2+1/delta)+log v. Integral de (1+log v)^j/v² finita. Isso mantém D(a)/a² em cada dilatação. Nenhuma troca de limite em j; Tonelli é aplicado apenas a majorantes positivas.

Para a>n^.1, até n^(2/3) conte H/a²+1 múltiplos, acima fixe b<=O(n^(2/3)), com no máximo um inteiro a em (n/sqrt b,(n+1)/sqrt b). Contagem O(n^.9+n^(2/3)). Tanto |A(t)| quanto m|A(b)| são <=tau(t)log t=n^o(1), pois m tau(b)<=tau(t) por fatores locais. Assim o erro normalizado é O(n^(-1/20)), inclusive para subconjuntos. Termos a=1 têm erro exatamente zero. Isto prova (1),(2).

A série sum D(a)log a/a² converge, logo (2) implica a taxa declarada Q=1. Para primorial z, seja E_p=sum_{h>=0}(2h+1)p^(-2h)=(1+p^-2)/(1-p^-2)^2. Produto sobre p>z é limitado e menos 1 << sum_{p>z}p^-2 <<1/(z log z). A série com log a é o mesmo produto multiplicado por sum_{p>z}(log p) [sum_{h>=1}h(2h+1)p^(-2h)]/E_p << sum_{p>z}log p/p² <<1/z. As duas estimativas seguem de Chebyshev por soma parcial. Como log(2+1/delta_a)<=O(log(2+L)), segue (3). A mesma demonstração de (1) permite restringir a>A, com a soma de D(a)/a² sobre essa cauda; ela tende a zero uniformemente por setor, até Q=1, tomando A->infinito após n->infinito.

## 4. Localização física exata: o erro nasce só em divisores próximos do centro

Escreva R(u)=sum_s c_s exp(ius/L), s real (combinações de log p), c_s inteiros, c_s=c_-s e sum c_s=m. O suporte satisfaz |s|<=2log a. Para x_d=log(b/d²), a representação Laurent e a simetria dão

    A(t)-m A(b) = (1/2) sum_{d|b} lambda(d)
                               sum_s c_s (|s|-|x_d|)_+.       (6)

De fato A(t)=(1/2)sum lambda(d')|log(t/d'²)|; a identidade de convolução de fases vem de agrupar expoentes locais, e (|x+s|+|x-s|)/2-|x|=(|s|-|x|)_+. Coeficientes c_s podem ser negativos; (6) NÃO fixa o sinal do erro. Em particular, se todos os divisores de b satisfazem |log(b/d²)|>=2log a, então A(t)=m A(b) exatamente. O controle (2) é absoluto e não precisa supor essa condição. (6) localiza a eventual próxima investigação de melhora da taxa, não constitui uma estimativa assinada de incidências.

## 5. Evidência computacional e fontes

Código exact_square_core_sector_test.js, corpo run efetivamente executado em V8 antes da criação da árvore Git. SPF até 1025², seis janelas, polinômios Laurent com pesos aditivos inteiros artificiais p (não logs) para identidade, multiplicidade, (6) e suporte exatos; pesos reais log p para (6) e oito frequências da fatorização e cota (4), em ponto flutuante com tolerância. Dados de massas de repetidos e de erro usam W real e são descritivos. Não há certificação de assíntotas nem de constantes de Shiu. Saída:
```json
{
  "cases": 1995,
  "repeated": 742,
  "overlap": 222,
  "localized": 684,
  "exactChecks": 2910,
  "phaseChecks": 5936,
  "maxRatio": 0.666666444456195,
  "rows": [
    {
      "n": 32,
      "repeated": 10,
      "exactlyLocalZero": 5,
      "absMass": 0.34745672493321517,
      "errorMass": 0.14030913697009628
    },
    {
      "n": 64,
      "repeated": 22,
      "exactlyLocalZero": 12,
      "absMass": 0.4263184001288393,
      "errorMass": 0.33435636844091526
    },
    {
      "n": 128,
      "repeated": 48,
      "exactlyLocalZero": 26,
      "absMass": 0.5902669012910877,
      "errorMass": 0.21040336354005157
    },
    {
      "n": 256,
      "repeated": 102,
      "exactlyLocalZero": 58,
      "absMass": 0.6814210346956071,
      "errorMass": 0.26322166088549065
    },
    {
      "n": 512,
      "repeated": 184,
      "exactlyLocalZero": 99,
      "absMass": 0.6071584633030785,
      "errorMass": 0.2356416987610316
    },
    {
      "n": 1024,
      "repeated": 376,
      "exactlyLocalZero": 221,
      "absMass": 0.741482523581109,
      "errorMass": 0.1980495951631184
    }
  ]
}
```

Fontes primárias conferidas, inclusive imagens das páginas: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (Shiu q=1 e uniformidade); Johnston–Yang, Some explicit estimates for the error term in the prime number theorem, arXiv:2204.01980v2, p.2 Cor.1.3, https://arxiv.org/pdf/2204.01980 (PNT global, usado apenas para Mertens). A dedução é deste caderno; sem reivindicar novidade na literatura.

Decisão: combinar a fatorização da 130 com extração de setor da 132 ANTES de integrar a frequência, evitando o compromisso artificial T moderado versus coeficiente exato. Limitação: não se controla a soma de todos os setores, não se obtém E_Q/H<2, não se melhora R_Q (quadrados próprios da convolução Lambda, distintos dos fatores quadrados em E_Q), não há Lean nem revisão independente. Legendre e RH permanecem abertas. Sem force, merge, PR upstream ou build remoto solicitado.
