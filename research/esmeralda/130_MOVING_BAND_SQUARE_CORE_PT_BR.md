# Etapa 130 — Banda móvel e remoção espectral de fatores quadrados

14/12/2026. HEAD inicial 5efa3277cc19bbca1a5b9fecc26e2c4233a0a502 (129), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 122,123,128,129. Resultados incondicionais para A^0, não para A exato. A melhoria é manter constantes uniformes quando T cresce e substituir o limiar de cardinalidade polinomial em T por um logarítmico.

## 1. Inclinação exponencial com frequência uniforme

Notação da 128: L=log n, H=2n+1, W=30v²(1-v)², v=(t-n²)/H, P_t(u)=prod_{p^e||t} sum_{j=0}^e (-1)^j exp(iu(e-2j)log p/L). Na janela aberta, lambda(t)=1 implica r=#expoentes ímpares par e >=2, pois não há quadrado perfeito. A^0=-(L/pi) integral_0^T phi_0(u/T)P_t(u)du/u²; phi_0 limitada por constante do kernel k fixo.

Para eta>=1 FIXO e u>=1, defina função multiplicativa não negativa f(p^e)=(e+1)eta min(1,u e log p/L) se e ímpar, e e+1 se e par. Então eta^r|P_t(u)|<=f(t), pois os fatores ímpares são somas de senos e os pares de cossenos. Para 0<u<=1, use g(p^e)=(e+1)eta min(3,e log p/L) se e ímpar, e e+1 se e par. Como sum e log p/L<=3 na janela n>=3, eta^r|P_t(u)|<=u^r g(t). NÃO use min(1,e log p/L) nessa última desigualdade: ela pode falhar, como ocorreu no primeiro teste.

Ambas as famílias satisfazem uniformemente Shiu: f(p^e),g(p^e)<=3eta(e+1), f(m),g(m)<=tau(m)^(1+log_2(3eta)), e os valores em p^e são <=A_eta^e. Logo os parâmetros de crescimento são independentes de n,u. Para u>=1, x<=4n²,

    sum_{p<=x} f(p)/p <= 2eta log u+O_eta(1).               (1)

Corte y=exp(L/u). Se 2<=y<=x, a parte p<=y é O_eta(1) por sum log p/p=log y+O(1) e u/L<=1/log 2; a parte p>y é <=2eta(log log x-log log y+O(1))<=2eta log u+O_eta(1). Se y>x use só a primeira parte; se y<2 use sum 1/p<=log log x+O(1)<=log u+O(1). A forma ponderada de Mertens segue da identidade dos fatoriais, Chebyshev e Stirling, e a recíproca por soma parcial (cf.123). Para g, a soma nos primos é O_eta(1). Shiu (q=1, alfa=1/3) dá na janela

    sum f(t) <<_eta H u^(2eta)/L (u>=1), sum g(t)<<_eta H/L.

Vale também para a janela escalada por 1/a², a<=n^.1, com x=n²/a², y=H/a²>=x^(1/3), log x comparável a L. A constante de Shiu depende de A,B,alfa, não da função particular: Nair–Tenenbaum, p.119.

Para R>=2 inteiro, T>=1 real, eta>1 fixo, integre u^R na faixa baixa e u^(2eta) na alta. Alturas de W e phi_0 limitadas dão

    (1/H) sum_{r>=R} W(t)|A^0(t)|
       <<_{eta,k} eta^(-R)[1/(R-1)+T^(2eta-1)].             (2)

Vale em cada janela com repetidos e qualquer máscara/subconjunto, por positividade. Sem constante oculta dependente de T. Em eta=2, O_k(2^-R T³). Para T=log n e R>=ceil((3+B)loglog n/log 2), B>0 fixo, cauda O_k((log n)^-B). A 129 exigia R>=3T² para theta=1/2, ou R de ordem T^(1/(1-theta)) com theta fixo. Para T fixo e R grande, a cota superexponencial da 129 continua útil. Com eta=1,R=2 a mesma integração dá massa absoluta total O_k(T). Isso não prova cota <2.

## 2. Fatorização pelo núcleo quadrado-livre

Escreva t=a²b, b squarefree, sem exigir gcd(a,b)=1. Para p^h||a, x=u log p/L, se p|b,

    sum_{j=0}^{2h+1} (-1)^j exp(i(2h+1-2j)x)
       = (2i sin x) sum_{j=0}^h exp(i(2h-4j)x).

Defina R_p como a segunda soma (não divida pelo seno); se p não divide b, R_p=sum_{j=0}^{2h}(-1)^j exp(i(2h-2j)x). Então P_t=P_b prod_{p|a}R_p, inclusive nos zeros de seno. Os R_p são reais; em zero, R_p(0)=h+1 se p|b, e 1 caso contrário. Não se pode substituir os fatores pares pela multiplicidade divisora. Seja m(a,b)=prod_{p|a,p|b}(h+1), D(a)=tau(a²). Usando |cos y-1|<=y²/2, |R_p|,|R_p(0)|<=2h+1, telescopagem dá

    |prod R_p-m(a,b)| <= 2D(a)(u log a/L)².                (3)

Cada erro local <=2(2h+1)h²x² e sum h²(log p)²<=(log a)². O resto não tem sinal atribuído. A fase P_b usa o MESMO L=log n; A^0_{n,T}(b) é a integral correspondente, não o coeficiente de outra janela.

## 3. Orçamento de repetidos com T móvel e aproximação quadrática

Para a<=n^.1, some |P_b| sobre núcleos b squarefree de paridade par na janela escalada, relaxando a máscara apenas no majorante positivo. Pela seção 1, eta=1, soma << H u²/(a² L) em ambas faixas (r>=2 para u<=1). Integrando e usando |prod R_p|<=D(a),

    (1/H) sum_{a>=2,(t,Q)=1} W(t)|A^0(t)|
       <<_k T sum_{a>=2,(a,Q)=1}D(a)/a²+O_k(n^(-.05)).     (4)

Todas as somas sobre t aqui e abaixo são na classe lambda(t)=1 da janela aberta. Para a>n^.1, contagem O(n^.9+n^(2/3)): até a<=n^(2/3) some H/a²+1, acima fixe b<=O(n^(2/3)), com no máximo um a. Cota |A^0(t)|<<_k L tau(t) uniforme em T>=1: integrando O(tau(t)u²) para u<=1 (r>=2 e massa log <=3), e O(tau(t)) para u>=1; integrais de 1 e u^-2 convergem. O mesmo vale para m A^0_{n,T}(b) pois m tau(b)<=tau(t). Assim cauda grande n^(-.1+o(1)) normalizada. Nenhum RH.

Aplicando (3) para a pequeno, a integral do erro usa u² da fase, u² da diferença e u^-2 do integrando. Integral_0^T u² du=T³/3. Segue

    (1/H) sum_{(t,Q)=1} W(t)|A^0(t)-m(a,b)A^0_{n,T}(b)|
       <<_k (T³/L²) sum_{a>=2,(a,Q)=1} D(a)(log a)²/a²
            + O_k(n^(-.05)).                              (5)

As séries convergem inclusive para Q=1 por tau(a²)=a^o(1). Erro pontual O_k(T³/L²+n^(-.05)), pequeno se T=o(L^(2/3)). A multiplicidade preserva sobreposição de a,b. A soma de núcleos inclui intervalos escalados e pesos W(a²b); não se deduz cancelamento entre eles.

Se Q é primorial até z>=2, a série de (4) é prod_{p>z}[(1+p^-2)/(1-p^-2)^2]-1 << sum_{p>z}p^-2 <<1/(z log z), por Chebyshev e soma parcial. Para z~D0 log n, (4) dá O_{D0,k}(T/(log n loglog n)+n^(-.05)). Em T fixo melhora por loglog n o orçamento EXATO da 122, mas apenas para A^0. Em T=log n ainda tende a zero. O descarte 122 continua mais útil para A exato em banda crescente; R_Q é soma separada. Não se aplica a quadrados perfeitos (r=0).

## 4. Testes, fontes e decisão

Fonte primária: Nair e Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (imagem da página conferida), teorema de Shiu e observação (b) para q=1. Não se atribuem (2)–(5) a esses autores.

Código moving_band_square_core_test.js, corpo run executado em V8 antes de publicar. Primeiro teste falhou na faixa baixa por usar min(1,e log p/L) indevidamente; corrigido para min(3,e log p/L) conforme seção 1. Teste final: identidade Laurent coeficiente a coeficiente para e=0..40 com inteiros exatos representáveis; fases e cotas com vetores sintéticos e inteiros reais nas janelas n=32,64,128,256,512,1024. Quadratura de ponto médio com k=2, phi_0 da 129; compara somas discretizadas, não certifica integrais/assíntotas. Erros em ponto flutuante, testes de fase com tolerância escalada. Saída efetiva:

```json
{
  "poly": 1763,
  "real": 1995,
  "synthetic": 80,
  "repeated": 822,
  "phase": 18675,
  "envelope": 66400,
  "integrals": 357,
  "maxError": 1.7462298274040222e-10
}
```

Decisão: usar inclinação exponencial antes da soma de primos para permitir T móvel sem perda de uniformidade, retirar fatores quadrados sem dividir por senos. (5) exige T moderado; (2),(4) não. Resta controlar a soma espectral principal e passagem ao A exato com T,c móveis; barreira do corretor positivo 129 não removida. Sem cota E_Q/H<2, melhoria R_Q, Lean, revisão independente ou reivindicação de prioridade. Legendre e RH permanecem abertas. Sem force, merge, PR upstream ou build remoto solicitado.
