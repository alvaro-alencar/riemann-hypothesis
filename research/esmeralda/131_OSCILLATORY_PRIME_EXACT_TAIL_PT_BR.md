# Etapa 131 — Média oscilatória dos primos e passagem direta ao coeficiente exato

14/12/2026. HEAD lido e4812508a240b144abf258fcc0cc123cf00d098c (130); main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 128–130 e código da 130. Resultado incondicional: controle da cauda de cardinalidade para A EXATO, e passagem de banda móvel a A sem o corretor positivo G, sem rugosidade. O preço é uma banda maior que log n. Não é cota decisiva para E_Q.

## 1. Lema de soma recíproca oscilatória

Sejam L=log n, H=2n+1, x=n², a=2/pi, w=u/L. Para n>=3, u>=1, defina S(u)=sum_{p<=x}|sin(w log p)|/p. Provamos, com constantes absolutas,

    S(u) <= a log u+O(1),                           1<=u<=L;
    S(u) <= a log L+2(1-a)log log(2+w)+O(1),         u>=L.    (1)

Use PNT quantitativo incondicional: pi(y)=li(y)+O(y (log y)^B exp(-c sqrt(log y))), B,c>0 fixos (Johnston–Yang, Cor.1.3). Para w<=1, soma parcial com g(y)=|sin(w log y)|/y, localmente absolutamente contínua, |g'|<=(1+w)/y² a.e., substitui S pela integral I=int_{log 2}^{log x}|sin(ws)|ds/s com erro O(1): termos de bordo limitados e integral de s^B exp(-c sqrt s) convergente. A convenção no limite inferior contribui O(1). Substitua v=ws. Em v<=1, |sin v|<=v; acima de 1, a função periódica |sin v|-a tem média zero e primitiva limitada. Integração por partes fornece int_1^Y (|sin v|-a)dv/v=O(1), uniformemente Y>=1. Como w log x=2u, resulta a primeira cota (1).

Para w>=1, ponha s0=C(log(2+w))², C absoluto grande, s0>=1. Se s0<log x, divida em p<=exp(s0) e restantes. A primeira parte é <=log s0+O(1) por Mertens (também consequência do mesmo PNT). Na segunda, soma parcial como acima tem erro O(1), pois (1+w) int_{s0}^infty s^B exp(-c sqrt s)ds=O(1) e os bordos são limitados, escolhendo C suficientemente grande. A integral é a log(log x/s0)+O(1): a primitiva limitada da função periódica dá erro O(1/(w s0)). Somando, a log L+(1-a)log s0+O(1) é a segunda cota. Se s0>=log x, Mertens sozinho dá log log x+O(1), que é <=a log L+(1-a)log s0+O(1). Não se presume equidistribuição dos primos em bandas arbitrariamente finas; o corte móvel é indispensável. As constantes não dependem de u ou n.

## 2. Aplicação de Shiu preservando a oscilação

Notação 128–130: W=30v²(1-v)², v=(t-n²)/H. Seja P_t(u)=prod_{p^e||t} sum_{j=0}^e (-1)^j exp(iu(e-2j)log p/L), r número de expoentes ímpares. Restrinja à janela aberta e lambda(t)=1; assim r>=2 e par (não há quadrado). Para eta>=1 FIXO, a função multiplicativa não negativa f(p^e)=eta^[e impar] |sum local| satisfaz f(p^e)<=eta(e+1) e f(m)<=tau(m)^(1+log_2 eta). Seus parâmetros de Shiu são uniformes em n,u; f(p)=2eta|sin(w log p)| EXATAMENTE, não a envolvente min(1,w log p). Ponha d=4eta/pi>1 e b=4eta(1-2/pi)>=0. Shiu para q=1, x=n², y=H, alfa=1/3, com (1), dá

    (L/H) sum_{t na janela} eta^r |P_t(u)|
       <<_eta u^d,                            1<=u<=L,
       <<_eta L^d [log(2+u/L)]^b,             u>=L.      (2)

Para 0<u<=1, use o peso g da 130: g(p^e)=(e+1)eta min(3,e log p/L) para e ímpar, e e+1 para e par. Como log t/L<=3, eta^r|P_t(u)|<=u^r g(t); Shiu dá sum g(t)<<_eta H/L. Restrito a r>=R>=2, obtemos (L/H)sum eta^r|P_t(u)|<<_eta u^R. O mesmo vale com W e qualquer subconjunto/máscara Q, pois W<=30/16. Nenhuma distribuição de primos na janela curta foi suposta. O uso do PNT quantitativo é global apenas.

## 3. Cauda de cardinalidade para A exato

A=L sum_{d|t}lambda(d)(log(t/d²)/L)_+. Como sum lambda(d)=0, sum lambda(d)log(t/d²)=0 por complementação e paridade, e P_t(u) real, a identidade elementar |x|=(2/pi)int_0^infty(1-cos(ux))du/u² fornece

    A(t)=-(L/pi) int_0^infty P_t(u) du/u².              (3)

Convergência absoluta para cada t: P_t=O_t(u^r) perto de zero e |P_t|<=tau(t) no infinito. Integre (2), use eta^-R para r>=R e Tonelli na majorante positiva. As integrais das três faixas são O(1/(R-1)), O_eta(L^(d-1)) e L^(d-1) int_1^infty [log(2+v)]^b dv/v² (finita). Logo, uniformemente em Q, inclusive Q=1 ou adaptativo,

    (1/H) sum_{lambda(t)=1,r>=R,(t,Q)=1} W(t)|A(t)|
       <<_eta eta^(-R) L^(4eta/pi-1).                  (4)

Eta=1,R=2 dá massa total O(L^(4/pi-1)), aproximadamente L^0.27324. Eta=2 dá 2^-R L^(8/pi-1), aproximadamente 2^-R L^1.54648. Assim R>=ceil((B+8/pi-1)log L/log 2) implica cauda O_B(L^-B), para B>0 fixo. Ao contrário da 130, (4) não é somente de A^0. Não exclui primos pequenos ou fatores repetidos. Não dá O(1), nem o limiar <2 para E_Q/H.

## 4. Passagem direta ao coeficiente exato com banda superlogarítmica

A^0 da 128 é (3) com multiplicador phi_0(u/T) de suporte [0,T], phi_0(0)=1. Para k>=2 fixo, phi_0(s)=phi(s)-(s/2)phi'(s), phi C² e par, logo |1-phi_0(s)|<<_k min(1,s²) para s>=0 (estenda phi_0 por zero). Sem usar G nem rugosidade, aplique a desigualdade triangular dentro da integral e (2). Para T>=L, as faixas [0,1], [1,L], [L,T], [T,infinito] dão respectivamente

    O(1/T²), O_eta(L^(d+1)/T²),
    O_eta(L^d/T [log(2+T/L)]^b),
    O_eta(L^d/T [log(2+T/L)]^b).

Na última, escreva u=Tv, v>=1, use log(2+Tv/L)<=log(2+T/L)+log v e integrabilidade de (1+log v)^b/v². A segunda faixa é absorvida pela terceira expressão mesmo se T=L (a faixa intermediária pode estar vazia; a expressão é um majorante válido). Segue

    (1/H) sum_{lambda(t)=1,r>=R,(t,Q)=1} W(t)|A(t)-A^0(t)|
       <<_{eta,k} eta^(-R) L^d/T [log(2+T/L)]^b.         (5)

Em eta=1,R=2,T=L^1.5, a cota é O_k(L^(4/pi-1.5)(log L)^(4-8/pi)), tende a zero (expoente -0.22676). Mais geral T=L^(4/pi+epsilon) com epsilon>0 fixo. Isso supera a barreira do corretor positivo da 129 por outro método, não refuta sua divergência para T fixo. A banda necessária é MAIOR que L, ao contrário da 124/128 rugosa; não afirmar erro o(1) para T=L. A cota para aproximação quadrática do núcleo da 130 não é pequena nesta banda, portanto não a combinamos indevidamente. É controle absoluto do erro ASSINADO após soma por divisores de cada t, não a soma dos módulos dos erros de cada dobradiça. (4) e (5) são pontuais, não médias sobre n. R_Q continua separado; r=0 explicitamente excluído.

## 5. Fontes, execução e limites

Fontes primárias consultadas: Nair–Tenenbaum, Short sums of certain arithmetic functions, Acta Math. 180 (1998), 119–144, p.119, https://tenenb.perso.math.cnrs.fr/PPP/ShortSums.pdf (imagem p.119, uniformidade Shiu q=1). Johnston–Yang, Some explicit estimates for the error term in the prime number theorem, arXiv:2204.01980v2, p.2 Cor.1.3, https://arxiv.org/pdf/2204.01980 (imagem p.2 conferida). Usamos só a forma assintótica incondicional desse PNT, não RH nem valores explícitos das constantes. Mertens recíproco segue por soma parcial do PNT. A dedução (1)–(5) é deste caderno, sem reivindicação de prioridade científica.

Código oscillatory_prime_exact_tail_test.js, executado em V8 nesta rodada. Peneira primos <=1048576, compara somas recíprocas e integrais para 32 pares n,u; o excesso normalizado alto é descritivo, NÃO uma certificação de constante. Testa integral periódica em 24 intervalos, multiplicador k=2 em 10000 pontos, 150 inteiros reais de paridade par não quadrados nas seis janelas n=32..1024, identidade das fases com enumeração de divisores, comparação do integral cru truncado em U=512 com A exato e o limite elementar L*tau/(pi U), e erro de três bandas contra envelope integral mais resto. Quadraturas de ponto médio em ponto flutuante com tolerância, sem certificação formal ou assintótica. Saída efetiva:

```json
{
  "primeTests": 32,
  "maxLowDiff": 0.18794908714037306,
  "maxHighExcess": 0.6764954790816443,
  "maxPeriodicDiff": 0.21038085476429158,
  "physical": 150,
  "repeated": 52,
  "phaseChecks": 900,
  "integrals": 450,
  "maxTailRatio": 0.013809305637512849,
  "maxBracketRatio": 0.8853978795676728,
  "maxMultiplierRatio": 1.6223685835102013
}
```

Decisão: usar a oscilação de |sin| na soma de primos antes de aplicar Shiu, e tratar a passagem ao coeficiente exato via frequências altas com corte móvel. A melhora da cauda de cardinalidade vale para A exato; ainda falta controlar a soma principal de baixa cardinalidade, R_Q e E_Q/H<2. Sem Lean, revisão independente ou prova de Legendre/RH. Sem force, merge, PR upstream ou build remoto solicitado.
