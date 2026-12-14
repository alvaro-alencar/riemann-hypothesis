# Etapa 126 — Regularização unilateral de ordem arbitrária e obstrução assinada no setor central

14/12/2026. HEAD inicial d53723e2aa95fd88357e2469853be629e719383c (125), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38,88,90,95,123–125. A identidade central de A e a fronteira Catalan já constam da 88: NÃO são novidades desta rodada. O ganho é sobre o erro espectral ASSINADO, não sobre a identidade algébrica anterior. Construímos uma família de regularizadores de mesma banda T que permite suprimir a direção indesejada do erro até qualquer potência fixa de T, em uma região geométrica bem definida; mostramos também que, nessa região, o erro líquido de direção oposta não é o(T^-2) uniformemente. Incondicional quanto a RH; o passo aritmético usa o crivo e a incidência da 124, ainda sem auditoria independente.

## 1. Enunciado

H=2n+1, L=log n, W=30v²(1-v)² na janela aberta, v=(t-n²)/H. Fixe inteiros m>=2, k>=2 e constante 1/(m+1)<c<1/m. C(n) contém t livres de quadrados na janela com exatamente 2m fatores primos >n^c. Escreva x_S=(log t-2 sum_{i in S} log p_i)/L e A=L sum_S (-1)^|S| (x_S)_+. Seja

    K_k(y)=C_k [sin(y/(2k))/(y/(2k))]^(2k),
    C_k=1/integral_R [sin(y/(2k))/(y/(2k))]^(2k) dy,
    K_{k,T}(y)=T K_k(Ty),
    h_{k,T}=x_+ * K_{k,T},
    A_{k,T}=L sum_S (-1)^|S| h_{k,T}(x_S),
    s_m=(-1)^m, D=A_{k,T}-A.

Então, para TODO T>=1 e n suficientemente grande em função de c,m,

    (1/H) sum_{t in C(n)} W(t) [-s_m D(t)]_+
              <<_{m,c,k} T^(-(2k-1)).                         (1)

Vale também sobre qualquer subconjunto de C(n), inclusive máscara adaptativa Q arbitrária. Em particular, k=2 recupera T^-3, k=3 fornece T^-5 e k=4 T^-7; para qualquer potência fixa M escolha k com 2k-1>=M. Não se afirma uniformidade em k crescente. A banda permanece [-T,T], mas a constante depende de k.

Para a soma assinada do setor completo, existe T0=T0(m,c,k) tal que, para N grande e T0<=T<=sqrt(log N),

    sum_{N<=n<2N} sum_{t in C(n)} W(t) s_m D(t)
                     asymp_{m,c,k} N²/T².                     (2)

Isso vale com máscaras primoriais que só excluam primos <=n^c, não com máscaras arbitrárias no limite inferior. Para m=3, o erro dominante A_{k,T}-A é negativo no bloco; (1) controla só o lado positivo. Para m=4, o dominante é positivo e (1) permite majorar A pelo coeficiente espectral com perda O(H/T^(2k-1)). O sinal NÃO se afirma para todo o setor rugoso com c pequeno, em particular c=.09 da 125.

## 2. Banda e erro exatos

A função sinc elevada a 2k é a característica da soma de 2k uniformes independentes em [-1/(2k),1/(2k)]. Sua densidade f_k é contínua, par, suportada em [-1,1], e por inclusão-exclusão é proporcional a sum_{j=0}^{2k} (-1)^j binom(2k,j) (s+1-j/k)_+^(2k-1). Como a característica é integrável, a inversão de Fourier dá a transformada de K_k igual a phi_k(s)=f_k(s)/f_k(0). Portanto C_k=1/(2pi f_k(0)), com f_k(0)>0, e phi_k é suportada em [-1,1]. K_k é densidade par, não negativa, com primeiro momento finito. Para k=2 obtemos exatamente K e phi da 124.

Ponha B_k(s)=integral_s^infinito (y-s)K_k(y)dy, s>=0. Então B_k(1)>0 e

    0<= B_k(s) <<_k (1+s)^(-(2k-2)),
    h_{k,T}(x)-x_+ = T^-1 B_k(T|x|),
    D/L = T^-1 sum_S (-1)^|S| B_k(T|x_S|).                 (3)

A cota segue de K_k(y)<<_k (1+|y|)^(-2k); a identidade segue por simetria e média zero, como na 124. A representação de banda finita, com o sinal EXTERNO correto, é

    A_{k,T}/L = -(-1)^m 2^(2m)/pi
      integral_0^T phi_k(u/T) prod_{p|t} sin(u log p/L) du/u².

A prova usa |x|=(2/pi) integral (1-cos(ux))du/u², complementação, sum_S (-1)^|S|=0 e produto (2i)^(2m) prod sin; as trocas são legítimas por primeiro momento finito e soma finita. Isso não é um corte na variável de zeros da zeta.

## 3. Cota pontual unilateral

Se |S|>=m+1, sum_{i in S} log p_i>(m+1)cL. Como log t/L<=2+O(1/(nL)), |x_S|>=gamma=(m+1)c-1>0 para n suficientemente grande. Para |S|<=m-1, use o complemento. Portanto TODOS os subconjuntos que podem aproximar o hiperplano central têm cardinalidade m e o MESMO sinal s_m. Os outros termos, mesmo se tiverem sinal oposto, são individualmente O_k((T gamma)^(-(2k-2))) dentro da soma (3). Descartar a contribuição não negativa dos centrais após multiplicar por s_m dá

    [-s_m D(t)]_+ <<_{m,c,k} L T^(-(2k-1)).

A contagem de rugosos em cada janela é O_c(H/L) pela prova de Selberg unidimensional da 124 (nível n^min(c/2,.01); resto O(n^.02)). W<=15/8. Somando obtém-se (1), sem média em n e sem hipótese de cancelamento. A mesma prova vale se a condição de rugosidade for substituída por separação uniforme |x_S|>=gamma para |S|!=m, desde que a contagem O(H/L) seja mantida. Não se pode extrapolar isso a c<=1/(m+1), pois partições de cardinalidades diferentes podem atingir a raiz, como na 125.

A cota ABSOLUTA completa da 124 permanece O(H(T^-2+n^-.18/T)) para cada k fixo: em (3) o envelope é dominado por (1+T|x_S|)^-2; repita a mesma integração de incidências M_n(s) da 124 eq.(2). Logo (1) é uma melhora unilateral, não bilateral. Se s_m=+1, A<=A_{k,T}+[-D]_+, de modo que (1) controla a perda numa majorante de A. Se s_m=-1, A>=A_{k,T}-[D]_+, controlando a minorante. Para obter majorante no setor de seis primos não basta (1).

## 4. A soma assinada ainda tem erro quadrático

A parte superior de (2) é a cota absoluta precedente, somando H=3N². Para a parte inferior, escolha 2m expoentes distintos a_i em (c,1), próximos de 1/m, com sum_{i<=m} a_i=sum_{i>m} a_i=1. Existem tais vetores: cada um dos dois simplexos de perturbações de soma zero tem dimensão m-1>=1, e as igualdades entre coordenadas são uma união finita de hiperplanos próprios. Fixe bandas disjuntas de raio delta suficientemente pequeno; os centros para m=3 e 4 usados no código satisfazem essa condição. Congele L0=log N.

Escolha 2m-2 primos independentes, excluindo o primeiro e o último, em suas bandas fixas p in (N^(a_i-delta),N^(a_i+delta)]. Escolha o primeiro com log p/L0 em banda de raio 1/(16T), centro 1-sum dos outros m-1 expoentes efetivamente escolhidos no primeiro grupo. Escolha por fim o último primo em (N²/P,4N²/P), P produto dos 2m-1 anteriores. Para T>=T0 e N grande os fatores ficam em bandas disjuntas ligeiramente ampliadas, todos >n^c (e <=n) para o n determinado por t. O subconjunto S dos primeiros m fatores satisfaz |x_S|<=1/(8T)+log(4)/L0<=1/T. Não exigimos unicidade de partição central: todas têm o mesmo sinal. Portanto por (3)

    s_m D(t) >= (L/T) [B_k(1)-O_{m,c,k}(T^(-(2k-2)))]
                >= B_k(1)L/(2T)

aumentando T0. A escolha de primos tem cardinalidade >> N²/(T L0), pelo mesmo argumento de Mertens ponderado e TNP da 125: sum 1/p nas bandas fixas >>1, na banda móvel >>1/T (erro O(1/L0) uniforme em compacto de expoentes positivos), e o último primo tem >>N²/(P L0) escolhas em intervalo de razão 4. Fatoração única e bandas disjuntas impedem multiplicidade. Não usamos distribuição de primos em intervalos curtos de comprimento sqrt(x).

Para manter W longe de zero, a incidência da 124 eq.(2), adaptada a subintervalos como na 125 sec.4, controla as duas faixas físicas de borda de comprimento rho H em cada janela. A testemunha d=produto dos primeiros m fatores, e=t/d, é um par ordenado distinto para cada t. Com s=1/T, os pares nessas bordas, somados no bloco, são

    O_c(rho N²/(T L0)+rho N/L0²+N^1.81).

O último termo é o(N²/(TL0)) na faixa T<=sqrt(L0). Escolha rho fixo suficientemente pequeno e depois N grande: uma fração fixa dos produtos permanece na região de W>=30rho²(1-rho)². Assim a massa da parte positiva de s_m D é >>N²/T². Subtraia a parte negativa total, O(N²/T^(2k-1)) por (1); aumentando T0 absorvemos essa perda. Isso demonstra (2) para o erro LÍQUIDO do setor completo, diferentemente da cota bilateral de partes separadas da 125. A prova depende da região geométrica de cardinalidade central e não exclui cancelamento entre OUTROS setores ou entre diferentes faixas de rugosidade.

## 5. Fontes, execução e decisão

Fonte primária relida: A. Selberg, An Elementary Proof of the Prime-Number Theorem, Annals of Mathematics 50 (1949), p.305, eq.(1.1), https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf (página visualizada). A aparente gralha da eq.(1.4) não é utilizada literalmente: a forma ponderada correta sum log p/p=log x+O(1) foi derivada de log(floor(x)!) na 125. O lema de incidências e a adaptação a bordas são reutilizados das 124–125; não se atribui a nova dedução a Selberg. A densidade de soma de caixas e sua transformada foram derivadas acima.

Código central_one_sided_smoothing_test.js: a primeira tentativa de execução falhou por precedência sintática JS de menos unário com exponenciação; corrigida, duas execuções do corpo run em V8 concluíram com os mesmos resultados, a segunda imediatamente antes da publicação. Geometria em inteiros com denominador 10000, duas faixas c=11/40 (m=3) e c=11/50 (m=4), todas as máscaras verificadas. 101 pontos com comparação de phi_2 à fórmula conhecida, 303 verificações de faixa de phi_k. Quadratura Simpson em ponto flutuante com k=2,3,4; testes físicos com crivo de primos até 500000 e produtos, quadrados, corte de rugosidade verificados por BigInt. Os casos foram construídos perto de uma partição central, não amostras aleatórias; não testam a assíntota de contagem, nem provam a cota unilateral. Não há certificação de quadratura ou Lean.

Saída efetiva:
{
  "phiChecks": 303,
  "geometry": 46080,
  "spectral": 288,
  "physical": 360,
  "physicalSigns": 360,
  "rows": [
    {
      "m": 3,
      "k": 2,
      "T": 64,
      "minScaled": 6.230978935674159,
      "maxScaled": 6.538416354455791
    },
    {
      "m": 3,
      "k": 2,
      "T": 128,
      "minScaled": 3.65895436867703,
      "maxScaled": 3.927016289146991
    },
    {
      "m": 3,
      "k": 2,
      "T": 256,
      "minScaled": 2.7554563910417755,
      "maxScaled": 2.950882475764388
    },
    {
      "m": 3,
      "k": 3,
      "T": 64,
      "minScaled": 8.956190620603962,
      "maxScaled": 9.318976953381537
    },
    {
      "m": 3,
      "k": 3,
      "T": 128,
      "minScaled": 4.94345707817655,
      "maxScaled": 5.271852070161515
    },
    {
      "m": 3,
      "k": 3,
      "T": 256,
      "minScaled": 3.4103942256094797,
      "maxScaled": 3.6870444710600623
    },
    {
      "m": 3,
      "k": 4,
      "T": 64,
      "minScaled": 11.92348544605116,
      "maxScaled": 12.33278247793774
    },
    {
      "m": 3,
      "k": 4,
      "T": 128,
      "minScaled": 6.54615400817903,
      "maxScaled": 6.927633533155927
    },
    {
      "m": 3,
      "k": 4,
      "T": 256,
      "minScaled": 4.205364311912149,
      "maxScaled": 4.548812921018225
    },
    {
      "m": 4,
      "k": 2,
      "T": 64,
      "minScaled": 36.893309172843544,
      "maxScaled": 39.480576778308034
    },
    {
      "m": 4,
      "k": 2,
      "T": 128,
      "minScaled": 22.242658100047947,
      "maxScaled": 24.194767478722724
    },
    {
      "m": 4,
      "k": 2,
      "T": 256,
      "minScaled": 13.606716050226169,
      "maxScaled": 15.7497141690219
    },
    {
      "m": 4,
      "k": 3,
      "T": 64,
      "minScaled": 51.89218978966841,
      "maxScaled": 55.10618575228631
    },
    {
      "m": 4,
      "k": 3,
      "T": 128,
      "minScaled": 31.32135065841385,
      "maxScaled": 33.86371779224828
    },
    {
      "m": 4,
      "k": 3,
      "T": 256,
      "minScaled": 18.459944302770964,
      "maxScaled": 20.837211703086723
    },
    {
      "m": 4,
      "k": 4,
      "T": 64,
      "minScaled": 66.71893377428194,
      "maxScaled": 70.42128663502746
    },
    {
      "m": 4,
      "k": 4,
      "T": 128,
      "minScaled": 41.31051277125039,
      "maxScaled": 44.366729961160445
    },
    {
      "m": 4,
      "k": 4,
      "T": 256,
      "minScaled": 24.104082570038827,
      "maxScaled": 26.71234254719593
    }
  ]
}

Decisão: não aumentar simplesmente a potência do regularizador para todo E_Q. Isso melhora a direção indesejada em setores centrais, mas a obstrução assinada (2) persiste para toda potência fixa k e para uma faixa não vazia de rugosidade. A tentativa de usar (1) como MAJORANTE em seis fatores tem o sinal invertido: a melhora disponível é uma minorante. O próximo controle necessário deve envolver a compensação com partições não centrais e os demais setores; não se obteve nova cota de R_Q, nem E_Q/H<2, nem eliminação de exceções. Nenhuma reivindicação de novidade científica, demonstração de Legendre/RH ou revisão independente. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
