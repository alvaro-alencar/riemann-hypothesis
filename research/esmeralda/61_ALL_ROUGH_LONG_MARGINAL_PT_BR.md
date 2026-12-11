# Etapa 61 — Certificado da marginal longa para todos os setores rugosos

11/12/2026. Base 8c55e472d09b93aa9bc1c45dde7562725aff2360; HEAD, etapas 58–60 e ponto de partida 34–35 lidos. Resultado incondicional em relação a RH, agregado, para uma classe de perturbações artificiais. Não é uma prova de Legendre, nem reivindicação de prioridade.

## 1. Enunciado

Use X=N², X<t<4X, n=floor(sqrt(t)), exclua quadrados, W=w((t-n²)/(2n+1)), w fixo periódico contínuo não negativo de integral 1. A0(t)=sum_{d|t,d²<t} lambda(d), A(t)=sum_{d|t,d²<t} lambda(d) log(t/d²). C=sum_{primos} W. L(t)=1_{P+(t)>sqrt(t)}. Defina para todo t (não só livres de quadrados)

    J(t)=A0(t)+2(1-L(t))-1_{t primo}.

Se b(t) em [0,2], b=0 nos primos, b=1 em compostos com P-(t)<=n^(1/4), seja Delta F=sum W(b-1)F. Provamos

    limsup (sum_{P-(t)>n^(1/4)} W |J|)/C < 0.895.

Em particular, se Delta A0=o(C) e Delta 1=o(C),

    liminf Delta L/C >= (1-0.895)/2 = 21/400.

A identidade exata é 2 Delta L=C+Delta A0+2 Delta 1-Delta J. Como |b-1|<=1, |Delta J| é limitado pela capacidade acima. Portanto não existe contramodelo agregado dessa classe conservando A0, massa e L, mesmo permitindo TODOS os setores compostos rugosos e inclusive quadrados próprios (não quadrados perfeitos). Não se necessita conservar A para a separação. O resultado reforça a Etapa 60, onde havia a restrição a três fatores. Vale para c>=1/4 também, pois a capacidade só diminui. O peso b pode depender de t, N e fase.

## 2. Identidades e sinais finitos

Se t é livre de quadrados com r fatores, para r par o pareamento complementar e a soma total de lambda igual a zero dão A0=0. Se L=1, escreva t=pm com p>m: todos os divisores pequenos são os de m, logo A0=0 se m>1; A0=1 se primo. Assim J=0 no setor longo. Nos triplos curtos A0=-2 e J=0 (Etapa 60). Nos setores pares curtos J=2. Nos produtos curtos de cinco primos, todos os cinco divisores primos são pequenos e nenhum produto de quatro fatores o é. Seja k a contagem dos 10 pares pequenos; há 10-k triplos pequenos por complementaridade. Logo A0=1-5+k-(10-k)=2k-14, J=2k-12. Os pares grandes se intersectam dois a dois, pois dois pares disjuntos com produto >sqrt(t) teriam produto >t. Uma família de arestas dois a dois incidentes em cinco vértices tem no máximo quatro arestas: ou todas partilham um vértice, ou estão num triângulo. Assim k>=6 e 0<=J<=8. No setor de sete fatores, |J|<=2^6+2=66 por contagem de divisores pequenos.

Além disso, para quatro primos distintos p<q<r<s, o coeficiente físico A(t) tem fórmula exata:

    A(pqrs)=0 se s>pqr;
    A(pqrs)=-4 log p se s<pqr e ps<qr;
    A(pqrs)=2 log(s/(pqr)) se s<pqr e ps>qr.

No primeiro caso os divisores pequenos são todos os de pqr, e a soma e a soma logarítmica se anulam. No segundo e terceiro, são 1, quatro primos e os pares pq,pr,min(ps,qr), donde A=2log(t)-2log(pq*pr*min(ps,qr)). Isto demonstra A<=0 pontualmente no setor de quatro primos distintos (sem restrição de rugosidade). Ele só reduz E_Q para qualquer Q e W>=0. Não deduzimos um sinal para todos os setores pares.

## 3. Contagem assintótica e fase

Escreva a=1/8. Para r=4,5,6,7, a contagem de produtos de r primos distintos rugosos, dividida por 3X/log X, tende à integral de 1/(u1...ur) sobre a região ordenada ui>=a, sum ui=1 (medida du1...du_{r-1}). Para r=4 impomos ainda ur<1/2 (setor curto). Denote os limites por B4,B5,B6,B7; para r>=5 contamos todo o setor para uma cota superior. Equivale a integrar sobre a região não ordenada e dividir por r!, por simetria.

Prova do modo zero: fixe os primeiros r-1 primos ordenados e ponha P seu produto, ui=log pi/log X. Longe das fronteiras ui=a, ui=u_{i+1}, u_r=1-sum_{i<r}ui e u_{r-1}=u_r (e u_r=1/2 quando aplicável), o último primo varia livremente em (X/P,4X/P), ou não há admissibilidade. O TNP uniformemente dá (3+o(1))X/(P u_r log X). As medidas de reciprocidade de cada primo convergem a du/u por TNP e somação parcial. Nas faixas de espessura epsilon junto às fronteiras, use o majorante O(X/(P log X)), pois o último primo admissível é >=X^a e 4X/P>=X^a. As medidas de reciprocidade em coordenadas compactas e a medida nula das fronteiras dão limsup normalizado O_a,r(epsilon). O corte móvel p>n^(1/4) está entre X^a e 4^a X^a, diferença incluída numa dessas faixas. Primeiro X->infinito, depois epsilon->0.

Para o modo de Fourier fixo k!=0, divida o maior primo s em blocos diádicos [R,2R); descarte casos em que o penúltimo primo >=R (fronteira de coordenadas que diferem O(1/log X)). O produto dos outros r-1 primos tem coeficiente indicador por unicidade da fatoração, agora independente de s. O corte curto é s<produto dos demais. Aplique o lema bilinear demonstrado na Etapa 58, seção 2, com U o maior comprimento dos dois fatores (s ou produto), V o menor, UV comparável a X, U>>sqrt X, V>>X^a. A condição de produto e a desigualdade entre fatores restringem as somas internas de correlação a intervalos. Portanto a economia por bloco é O_k(X^(1-a/2)), e O(log² X) blocos dão o(X/log X). As fronteiras removidas custam o(X/log X) pelo modo zero. Como |(t-n²)/(2n+1)-{sqrt t}|<=1/(4(2n+1)), a aproximação uniforme por polinômios trigonométricos transfere o modo zero para cada kernel fixo w. A equidistribuição de {sqrt p} de Tolev dá C~3X/log X. Não há uniformidade para kernels/frequências crescentes.

Para r=8, cada primo está entre X^a e 4X^a, pois os outros sete excedem X^a. A contagem é O(X/log^8 X) por TNP, desprezível. Para n grande, Omega(t)<=8 no suporte rugoso, pois n^(9/4)>(n+1)². Mesmo permitindo fatores repetidos, a quantidade de rugosos não livres de quadrados é <=sum_{p>X^a}4X/p²=O(X^(1-a)); |J|<=2^8+3 por contagem de divisores (também |A|<=2^8 log(4X)). Sua contribuição agregada é o(C) para W limitado. Assim todos os setores foram contemplados, sem congelar a contribuição dos quadrados próprios.

## 4. Certificado racional superior para as integrais

Para r=6,7, o volume não ordenado é (1-ra)^(r-1)/(r-1)!. O produto dos ui é >=a^(r-1)*(1-(r-1)a): a concavidade de sum log ui implica mínimo num vértice do simplex deslocado. Dividindo ainda por r!, segue B6<=2/2025 e B7<=1/907200.

Para r=4,5 usamos cubatura SUPERIOR com prova de erro unilateral, não quadratura aproximada. Ponha m=8, h=1/(8m), ui=(m+ji+vi)/(8m), ji inteiros >=0 e 0<=vi<1. A restrição sum ui=1 dá sum ji=(8-r)m-k e sum vi=k, inteiro 1<=k<=r-1 salvo fronteiras de medida zero. Para r=4 curto imponha ji<=3m-1 (ui<1/2); para r=5 nenhuma restrição adicional. O volume projetado de cada célula na medida du1...du_{r-1} é

    h^(r-1)/(r-1)! * Ar(k),
    Ar(k)=sum_{j=0}^k (-1)^j binom(r,j)(k-j)^(r-1).

Isto decorre de inclusão-exclusão no volume do cubo unitário recortado pela soma: o volume projetado da seção é a derivada do volume cumulativo (ou a convolução de r indicadores unitários). A densidade na célula é <=(8m)^r/prod(m+ji). Logo

    Br <= 1/[(r-1)! r!] * sum_{k, ji} (8m Ar(k))/prod(m+ji).

O script enumera TODAS as composições ordenadas ji e arredonda cada parcela para cima em unidades de 10^-12 via BigInt, e compara o resultado racional por multiplicação cruzada. Não há dependência de ponto flutuante na certificação. Resultado: B4<314/1000, B5<33/1000 (aproximações dos limites SUPERIORES calculados: 0.3134808684337917, 0.03298866662984445). São 15360 e 55776 células, respectivamente. A capacidade total está limitada por

    2 B4+8 B5+2 B6+66 B7
      < 2*(314/1000)+8*(33/1000)+4/2025+66/907200 < 895/1000.

A última comparação também foi executada em BigInt. Com as seções 1–3 resulta o certificado.

## 5. Testes executados e saída

O corpo run de long_marginal_all_rough_test.js foi executado duas vezes em V8. SPF até 4.194.304; identidades por máscaras de divisores livres de quadrados, com logaritmos substituídos por pesos aditivos inteiros p (para A4, escolha do ramo pela comparação de produtos reais inteiros, não pelo substituto). Todas as operações nessas identidades são inteiras exatas na escala usada. A certificação das integrais é racional exata BigInt. As razões suaves são em ponto flutuante. A contagem roughSquareful inclui rugosos não livres de quadrados, inclusive quadrados perfeitos; a cota analítica os majorou por excesso. Os dados J/C são só dos livres de quadrados, não usados como prova da cota assintótica.

```json
{
  "grid": {
    "B4": 0.3134808684337917,
    "B5": 0.03298866662984445,
    "cells4": 15360,
    "cells5": 55776
  },
  "checks": 2549833,
  "four": 437674,
  "five": 103870,
  "roughSquareful": 61825,
  "blocks": [
    {
      "N": 128,
      "C": 4642,
      "J": 480,
      "Cw": 4632.938837881005,
      "Jw": 487.77510342013306,
      "counts": [
        0,
        4642,
        7230,
        2827,
        240,
        0,
        0,
        0,
        0
      ],
      "ratio": 0.1034037052994399,
      "ratioSmooth": 0.10528416637661239
    },
    {
      "N": 256,
      "C": 16458,
      "J": 3640,
      "Cw": 16534.891780760554,
      "Jw": 3613.074138459424,
      "counts": [
        0,
        16458,
        28074,
        13407,
        1799,
        26,
        0,
        0,
        0
      ],
      "ratio": 0.2211690363349131,
      "ratioSmooth": 0.2185121128318164
    },
    {
      "N": 512,
      "C": 59025,
      "J": 11012,
      "Cw": 59080.61403607893,
      "Jw": 11091.547773410412,
      "counts": [
        0,
        59025,
        97432,
        43822,
        5353,
        76,
        0,
        0,
        0
      ],
      "ratio": 0.18656501482422702,
      "ratioSmooth": 0.18773582425255608
    },
    {
      "N": 1024,
      "C": 213922,
      "J": 57892,
      "Cw": 214141.16857283041,
      "Jw": 57717.6787241969,
      "counts": [
        0,
        213922,
        370524,
        183914,
        27734,
        731,
        0,
        0,
        0
      ],
      "ratio": 0.2706220024120941,
      "ratioSmooth": 0.269530978601001
    }
  ]
}
```

## 6. Fontes e limites

D. I. Tolev, On the joint distribution of the fractional parts of different prime powers, Russian Math. Surveys 44:6 (1989), 192–193, DOI 10.1070/RM1989V044N06ABEH002296, texto original com teorema recuperado em https://www.mathnet.ru/links/1e8408f72e7dfa4127bc4f681755c2d4/rm1951_eng.pdf#page=1 (inspeção visual novamente redirecionada ao portal). Caso l=1, alpha=1/2. Andrew Granville, Sieving intervals and Siegel zeros, Acta Arith. 205 (2022), DOI 10.4064/aa201002-25-6, p.2, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf (texto e página visual conferidos), contexto de paridade clássica, não fonte do certificado novo. Para a transferência bilinear usamos a demonstração da Etapa 58, que explicita o teste clássico de segunda derivada.

Decisão: a marginal longa tem agora uma separação agregada provada para toda a família rugosa c>=1/4, não apenas setores baixos. Próximo alvo é estimar L e J por janela de modo que a identidade seja útil sem assumir informação equivalente à presença dos primos; em particular investigar se o suporte de cofatores pequenos permite obter uma diferença pontual entre os modelos. Nada aqui controla as modificações nos compostos com fator pequeno, pesos fora de [0,2], ou a distribuição em uma janela individual; a Etapa 34 para Q fixo não pode ser aplicada automaticamente ao crivo móvel. A própria marginal L inclui primos; não usamos seu valor conhecido para inferir Legendre. Não há cota pontual decisiva de E_Q, nem revisão independente, novidade certificada ou formalização Lean. Sem merge, PR ou build remoto solicitado. Legendre e RH em aberto.
