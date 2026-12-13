# Etapa 120 — Distribuição uniforme das âncoras semiprimas e localização da anomalia superior

13/12/2026. HEAD inicial ad3e968e9b06b5991011067b6891e283bd7f6702 (119), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 38,77,96,99,106–109,118–119. A 114 obteve concentração uniforme nos cortes semiprimos com economia logarítmica na fração excepcional; a 118 melhorou a frequência a polilogaritmos para a MASSA TOTAL. Nesta rodada transferimos a estimativa agregada de 118 à distribuição inteira dos tamanhos dos fatores, preservando a escolha do corte depois de observar a janela. Obtemos também controle comum de testes Lipschitz sem a perda do máximo e uma localização dos setores positivos necessária numa hipotética lacuna. Não é cota pontual em todas as bases nem uma demonstração de Legendre/RH.

## 1. Resultados sob RH

H=2n+1, W_n(t)=30v²(1-v)², v=(t-n²)/H no suporte. Seja

    U(n,c)=sum_{n²<pq<(n+1)², p<q primos, p<=n^c} 2log p W_n(pq),
    K(c)=2log(2/(2-c)), 0<=c<=1,
    L=log N, l=log log N,
    M(n)=sup_{0<=c<=1}|U(n,c)/H-K(c)|.

Todo menor fator p é <=n, pois p<q e p>=n+1 implicaria t>(n+1)². Com as entradas da 118 e sua cota de fronteira incondicional da 110, para todo inteiro J>=0,

    sum_{N<=n<2N} (M(n)-C(l/L+2^-J))_+² << L²(J+1)².      (1)

Constantes absolutas, independentes de J. Em particular, para C1 l/L<=eta<=1,

    #{n: M(n)>eta} << L² eta^-2 (1+log(1/eta))².          (2)

Para tolerância fixa, O_eta(log² N) exceções para TODOS os cortes simultaneamente, inclusive cortes escolhidos adaptativamente. Isto melhora 114, eq.(1), que daria O_eta(N(l/L)²) exceções para o máximo, e estende 118, eq.(1), que tratava somente c=1. O piso de erro C l/L permanece. Não melhoramos a cota de 118 para c=1.

Considere a medida positiva μ_n em [0,1] que coloca peso 2log p W_n(pq)/H em c=log p/log n para cada par. A medida limite ν tem densidade K'(c)=2/(2-c). Para todo conjunto de funções reais absolutamente contínuas f com |f(1)|<=1, |f'|<=1 quase sempre, defina

    T(n)=sup_f |integral f d(μ_n-ν)|.

Demonstramos adicionalmente

    sum_n (T(n)-C2 l/L)_+² << L².                         (3)

O conjunto excepcional para testes Lipschitz (inclusive funções escolhidas após observar a janela) tem portanto cardinalidade O(eta^-2 L²), eta>=2C2 l/L, sem a perda log²(1/eta) do máximo sobre indicadores. Por exemplo, o centro do primeiro momento dos tamanhos logarítmicos dos fatores menores é

    integral_0^1 2c/(2-c) dc = 4log 2-2 = 0.7725887222...

Não confundir medida com probabilidade: a massa limite é 2log2, não 1.

## 2. Energia de intervalos e máximo diádico

Congele D=floor(N/L). Ponha B_p(n)=sum_m Λ(m)W_n(pm). A 118, lema (3), deduz de Bui–Florea–Milinovich, Teorema 3.1, e da fórmula explícita suavizada, sob RH,

    ||sum_{d<=D} a_d(B_d/H-1/d)||_{l²(N<=n<2N)}
        << L (sum |a_d|²/d)^(1/2).                       (4)

Os coeficientes são fixos no bloco, a norma não normalizada. Não é legítimo introduzir máscaras arbitrárias de n no lado esquerdo sem justificar. O Teorema 3.1 publicado tem termo principal diagonal N_zeta(T) sum |a_d|²/d, correção -T/pi Re sum overline(a_{kd}) a_d Λ(k)/(kd) e erro O(D log²(DT) sum |a_d|²/d), na notação da 118. Conferido novamente o enunciado no texto integral. Aqui reutilizamos (4), não refazemos integralmente a derivação espectral anterior.

Para p<=D,

    c_p(n)=2log p/(2log n-log p)
          =2 sum_{j>=1} (L/log n)^j b_{p,j},
    b_{p,j}=(log p/(2L))^j.

Pelo Mertens ponderado (sum_{p<=x} log p/p=log x+O(1)), sum_{p<=D} |b_{p,j}|²/p << 4^-j: use (log p/L)^(2j)<= (log p/L)^2 e soma parcial. Para qualquer intervalo I em [0,1], escreva

    A_I(n)=sum_{p<=D, log p/L in I} c_p(n)(B_p/H-1/p).

Use intervalos semiabertos à esquerda, fechados à direita, para cada nível diádico, evitando duplicação de primos nas fronteiras. Para QUALQUER partição fixa P em intervalos disjuntos, (4) aplicado a b_{p,j} 1_I, seguido de Minkowski na norma l² conjunta sobre n,I, fornece

    (sum_I sum_n |A_I(n)|²)^(1/2)
       <=2 sum_{j>=1}(sum_I ||sum_{p in I} b_{p,j}(B_p/H-1/p)||²_2)^(1/2)
       << L sum_{j>=1}2^-j << L.                        (5)

O multiplicador (L/log n)^j<=1 é aplicado fora da soma de coeficientes fixos. A série converge em norma pela mesma cota. Em cada nível, a energia paga os primos uma vez, não o número de blocos.

No nível mais fino J, qualquer prefixo (0,k/2^J] é união disjunta de no máximo um intervalo de cada nível 0,...,J (representação binária de k, com o intervalo inteiro para k=2^J). Logo

    max_k |A_(0,k/2^J](n)| <= sum_{h=0}^J max_{I no nível h}|A_I(n)|.

A norma l² de cada máximo é <=(sum_{I,n}|A_I(n)|²)^(1/2)<<L por (5). Portanto a norma l² do máximo de todos os prefixos da malha é O(L(J+1)). Nenhuma hipótese de independência dos prefixos ou dos zeros.

## 3. Transferência uniforme para os cortes físicos

Para s em [0,1] defina

    G_n(s)=H^-1 sum_{p<=min(D,N^s), p<q, pq na janela} 2log p W_n(pq),
    K_n(s)=K(min(sL,log D)/log n).

A substituição de log q por log(n²/p) no semiprimo, a remoção das potências próprias de q e a soma de Mertens da seção 3 da 118 têm erros absolutos uniformes em s. Detalhe: a diferença de log q é O(1/N) por termo e o número de semiprimos <=H; a massa de potências próprias é O(N^(2/3)L²) antes de normalizar, pelo mesmo majorante positivo da 118, que não aumenta ao restringir p. Por soma parcial com 2/(2log n-log p), de tamanho e variação O(1/L), a centralização é K_n(s)+O(1/L) para todos s. Assim

    |G_n(s)-K_n(s)-A_(0,s](n)| <= C/L

para N suficientemente grande. Aqui o erro O(N^-1/3 L²) foi absorvido em O(1/L). Na malha, a parte acima do piso C/L tem norma l² O(L(J+1)).

G_n é crescente (pesos semiprimos positivos) e K_n é crescente e 2-Lipschitz. Entre dois pontos consecutivos de uma malha de passo 2^-J, a discrepância em módulo é limitada pela maior discrepância dos extremos mais 2·2^-J. Isto vale também nos saltos de G_n, sem continuidade presumida. Para passar ao corte físico c, tome s=min(1,c log n/L). Como D<=N, o corte min(D,N^s) é exatamente min(D,n^c). A diferença K_n(s)-K(c) é O(l/L) uniformemente: log n-log D=O(l), K é 2-Lipschitz. Finalmente, toda a cauda p>D tem massa normalizada O(l/L) PONTUALMENTE pela 110 (eq.(1) com Q=1, a=1, eta=1-log D/log n). Por positividade, a mesma cota vale para qualquer subcauda. Não multiplicamos os erros determinísticos por sqrt(N). Segue (1). Escolher J=ceil(log2(C3/eta)) com C3 fixo suficientemente grande prova (2), por Chebyshev, quando eta>=C1 l/L.

## 4. Testes Lipschitz sem perda maximal

Para cada s fixo, a energia (5) para um único intervalo dá ||A_(0,s]||_2<<L uniformemente em s. Para os cortes físicos c dependentes de n, NÃO aplicamos (4) diretamente. Defina a função erro truncado e transferido da seção 3 por s_n(c)=min(1,c log n/L). Então

    |U(n,c)/H-K(c)| <= C l/L + |A_(0,s_n(c)](n)|.

Na região c<=L/log n, mude a variável s=c log n/L: dc=(L/log n)ds<=ds. No restante s_n(c)=1. Integração e soma finita sobre n, usando a cota para cada s fixo e para o extremo s=1, dão

    sum_n integral_0^1 (|U(n,c)/H-K(c)|-C l/L)_+² dc << L².

Também a norma l² da parte positiva do erro no extremo c=1 é O(L), pela mesma entrada. Para cada f admissível, integração por partes de Stieltjes (ou Fubini usando f(c)=f(1)-integral_c^1 f'(u)du) dá

    integral f d(μ_n-ν)
      = f(1)(U(n,1)/H-K(1)) - integral_0^1 f'(c)(U(n,c)/H-K(c)) dc.

Consequentemente T(n) é limitado pelo erro absoluto no extremo mais a integral do módulo do erro acumulado. Retire os dois pisos determinísticos, aplique Cauchy–Schwarz na integral (intervalo de comprimento 1) e Minkowski na norma l². Isso prova (3). Não se exige derivada contínua, nem se inclui a família de todos os indicadores no resultado Lipschitz.

## 5. Consequência para a anomalia assinada (reutiliza lemas anteriores, não prova Legendre)

Em qualquer módulo Q<=n^eps da 112, U_Q(n,c) difere de U(n,c) em O(H l/L) PONTUALMENTE, para todos c: os semiprimos são positivos e a diferença em qualquer corte está entre zero e a diferença total da 112. Assim (1)–(3) valem com ajuste dos pisos também para essas máscaras simultâneas. Não se afirma isso para F_Q repetido sem sua equivalência específica.

Para localizar o setor superior basta Q=1, t livre de quadrados. Defina E_<=c^sf como a soma assinada sobre os compostos de paridade par com menor primo <=n^c; V_>c^sf como a soma assinada dos com >=4 fatores pares e menor primo >n^c. Há constantes C4,kappa>0 tais que para cada c>0 fixo suficientemente pequeno,

    limsup sup_{N<=n<2N} |E_<=c^sf|/H <= C4 c^kappa.     (6)

Esta versão squarefree segue das entradas INCONDICIONAIS do projeto 107 e 109: se o segundo primo q<=N^beta, use a soma em módulo POR ÂNCORA de 107, exp(-b/beta). Nessa faixa, semiprimos não ocorrem pois pq<=N^(2beta)<n². Se q>N^beta, restrinja o majorante positivo misto de 109 eq.(6) a a=1 e Z=(2N)^c, com erro O(2^(3/beta)c/beta). Escolha beta=6log2/log(1/c) e reduza c para satisfazer beta<=c0 e c<beta, e tome primeiro N->infinito com beta fixa. O expoente kappa=min(1/3,b/(6log2)) funciona. Reutilizamos os lemas recíprocos de 105–107 e o majorante misto, ainda sem revisão independente; NÃO deduzimos a cota squarefree simplesmente retirando os repetidos de uma soma assinada.

Pela assíntota F_{1,1}=2H+o(H) da 65 e pela partição da 119, se P(n)=0, temos EXATAMENTE a decomposição

    F_{1,1}=E_<=c^sf+[U(n,1)-U(n,c)]+V_>c^sf.

Em uma hipotética lacuna que não esteja na exceção de (2), segue

    V_>c^sf/H >= 2-2log2+K(c)-2eta-C4 c^kappa-o(1).

Logo, escolhendo c fixo suficientemente pequeno e eta=1/20, a contribuição POSITIVA de inteiros livres de quadrados com >=6 fatores, todos >n^c, deve ser pelo menos 0.4H (pois o setor de quatro fatores é não positivo pela 38). Pela 118 todos os primos desses termos não nulos são <=n. São agora finitos os setores possíveis: omega(t)<=2/c+o(1), mesmo que esse limite seja enorme. A novidade prática é que a localização não pressupõe que o corte que interessa seja escolhido previamente, e a massa semiprima distribuída por intervalos de tamanhos está normal simultaneamente. Isso não exclui a lacuna: pode ocorrer dentro da exceção de (2), ou o setor positivo pode de fato atingir essa massa. Como as próprias lacunas já integram o conjunto excepcional para P/H (118–119), não reivindicamos melhora da cota clássica para a quantidade de lacunas, nem uma prova de que elas se intersectem pouco com as exceções semiprimas.

## 6. Execução, fontes e limites

Fonte primária: H. M. Bui, A. Florea, M. B. Milinovich, Negative discrete moments of the derivative of the Riemann zeta-function, Bull. London Math. Soc. 56 (2024), 2680–2703, DOI 10.1112/blms.13092, Teorema 3.1, https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/blms.13092 (enunciado HTML reconferido nesta rodada, incluindo hipóteses, correção fora da diagonal e erro). O máximo diádico acima é provado diretamente e a transferência a U(n,c) é dedução do projeto. Para contexto da diferença entre frequência e inexistência de exceções: D. Bazzanella, Prime numbers between squares (2004), https://iris.polito.it/handle/11583/2496963 (resumo do autor consultado). A fronteira 110, o lema 118 e a assíntota 65 foram reutilizados; não há certificação ou auditoria independente integral dessas entradas.

Código maximal_semiprime_anchor_test.js, corpo run executado em V8 antes da publicação. Aritmética BigInt para decomposição binária e desigualdade de energia em vetores assinados artificiais (120 vetores). Crivo SPF até 1024², 992 janelas reais; convolução de Mangoldt e decomposição exata formal em contribuições primas e potências, com comparações numéricas de logs e kernel em ponto flutuante (tolerância 2e-12). A malha compara somas por classes a prefixos por filtro direto; monotonicidade testada nos dois lados de saltos reais. A identidade de integração por partes testada para f(c)=c,c² com integração de cada átomo; não é teste do teorema espectral. Escalas pequenas não representam a assíntota; nenhuma alegação de constante efetiva ou prova numérica.

Saída efetiva:
{
  "exactPrefixes": 12396,
  "exactEnergy": 120,
  "windows": 992,
  "physicalPrefixes": 32630,
  "powerChecks": 16512,
  "gridChecks": 64480,
  "momentChecks": 1984,
  "maxResidual": 4.849636317527661e-16,
  "rows": [
    {
      "N": 32,
      "D": 9,
      "semiprimes": 813,
      "rmsTotal": 0.4448604202947144,
      "rmsTruncatedDilation": 0.06742430268367759,
      "rmsUniformCDF": 0.49377364070457075,
      "meanLogMoment": 0.5812213623708529
    },
    {
      "N": 64,
      "D": 15,
      "semiprimes": 3055,
      "rmsTotal": 0.38528465365934333,
      "rmsTruncatedDilation": 0.0704753262651349,
      "rmsUniformCDF": 0.4340046969418077,
      "meanLogMoment": 0.6264786776329084
    },
    {
      "N": 128,
      "D": 26,
      "semiprimes": 11443,
      "rmsTotal": 0.3251680505531551,
      "rmsTruncatedDilation": 0.06451611604883768,
      "rmsUniformCDF": 0.3662324974769937,
      "meanLogMoment": 0.6576001832478552
    },
    {
      "N": 256,
      "D": 46,
      "semiprimes": 42845,
      "rmsTotal": 0.2891135866928721,
      "rmsTruncatedDilation": 0.05097107170371584,
      "rmsUniformCDF": 0.32173921853580906,
      "meanLogMoment": 0.6745626690931613
    },
    {
      "N": 512,
      "D": 82,
      "semiprimes": 161138,
      "rmsTotal": 0.24844258779333128,
      "rmsTruncatedDilation": 0.039246255221901824,
      "rmsUniformCDF": 0.27923692866044114,
      "meanLogMoment": 0.6963760429365485
    }
  ]
}

Decisão: a descrição em todos os cortes melhora o resultado de 114, mas a transferência de (4) continua incapaz de alcançar os cofatores longos da 118 ou excluir uma exceção individual. A localização da seção 5 aponta para blocos rugosos de >=6 fatores, não para outra melhoria de frequências de quadrados próprios. Não melhoramos R_Q nem a desigualdade decisiva E_Q/H<2, não demonstramos Legendre ou RH, não houve certificação Lean nem revisão independente, e originalidade científica não foi estabelecida. Sem force, merge, PR upstream, build remoto solicitado ou despesa externa.
