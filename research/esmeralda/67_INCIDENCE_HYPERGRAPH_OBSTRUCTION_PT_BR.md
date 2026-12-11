# Etapa 67 — Obstrução de incidência completa por emparelhamento de triplos e semiprimos

11/12/2026. Base 181b7f9080d321de0c25bd44f9f04ed727d87452 (66). Lidas novamente 65–66, 46–48, 51, 55–57. A etapa 66 controla marginais conjuntas separáveis até n; agora testamos uma classe de perturbações que preserva EXATAMENTE TODAS as incidências de divisores até um nível D>=n, inclusive as marginais conjuntas. O resultado é finito, incondicional, e não usa as assíntotas anteriores. Não é uma janela sem primos nem prova de Legendre.

## 1. Estrutura de incidência e critério de capacidade

X=n², H=2n+1, B=(n+1)², W(t)=30((t-X)/H)^2(1-(t-X)/H)^2 na janela. A=A1 e A0 são os coeficientes centrados das etapas anteriores. Fixe n<=D<X e 1<=z<n. Considere apenas:
- primos l da janela;
- semiprimos distintos p q na janela, z<p<=n, q>D;
- triplos distintos T=pqr na janela, z<p<q<r<=n, pq>D (portanto todos os pares >D).

As três classes são livres de quadrados e têm fator mínimo >z. O vetor (1_{d|t})_{1<=d<=D} é, respectivamente, e_1, e_1+e_p, e_1+e_p+e_q+e_r. Aqui e_d é a coordenada de índice d. Essas descrições são EXATAS, inclusive para divisores compostos e potências. Nos três setores (A,A0) são respectivamente (log l,1), (2 log p,0), (0,-2), pela enumeração de divisores curtos e complementaridade. Nenhuma igualdade de logaritmos aproximada é usada nestas fórmulas.

Considere pesos artificiais b(t) em [0,2], iguais a 1 fora destas classes. Restrinja as alterações de massa W(t)(b(t)-1) a -x_l nos primos, +u_{pq} nos semiprimos e -a_T nos triplos, onde todos os parâmetros são não negativos e não excedem W do respectivo inteiro. Ponha C'=sum x_l, S'=sum x_l log l e V_p=sum_{q:pq admissível}W(pq). Então a preservação de TODAS as incidências até D é equivalente a

    sum_T a_T=C'/2,
    sum_{q:pq admissível} u_{pq} = sum_{T:p|T} a_T, para cada p.

De fato, as coordenadas primas impõem a segunda igualdade; somá-las dá sum u=3 sum a. A coordenada 1 impõe -C'+sum u-sum a=0, logo a primeira. As demais coordenadas são zero no suporte. Como os semiprimos pertencem a um único p, existe uma distribuição u dentro das suas capacidades se e somente se

    0<=a_T<=W(T),   sum_{T:p|T} a_T<=V_p.

A preservação de A0 segue exatamente de -C'+2 sum a=0. A variação de A é

    Delta A = -S'+2 sum_T a_T log T.

Assim o critério necessário e suficiente para preservar também A, dentro da classe de sinais especificada, é a condição adicional 2 sum a_T log T=S'. Para eliminar TODOS os primos, fixe x_l=W(l). O problema passa a ser um programa linear finito em a_T, com restrições de capacidade de um hipergrafo de arestas triplas e duas igualdades de massa e log. Não se afirma que seja sempre viável. Para remoção parcial, os x_l também podem variar nos intervalos permitidos.

Sem impor a igualdade logarítmica, a capacidade máxima removível (limitada pela massa original C) é

    min(C,2 L),    L=max sum_T a_T sujeito às capacidades acima.

A restrição adicional de massa pode ser atingida por escala dos a_T. A dualidade de programação linear finita dá

    L=min [sum_p V_p y_p+sum_T W(T) h_T],
    y_p,h_T>=0,  sum_{p|T}y_p+h_T>=1.

Uma majorante elementar, usada no experimento, é min(sum W(T), (sum V_p)/3), removendo primeiro as arestas que têm algum vértice com V_p=0 e somando só os vértices restantes. A soma gulosa de arestas com capacidades residuais é uma minorante, não um cálculo do ótimo. O limite para a massa removível é duas vezes a capacidade das arestas.

Mesmo sem impor a igualdade logarítmica, |Delta A|<=C' log(B/X)<=2 C'/n, pois os dois conjuntos de pesos não negativos têm massa C'. Logo a discrepância já é muito inferior à escala H/log^M n para qualquer M fixo quando C'<=||w||_infty H. Não é necessário supor um teorema de distribuição de primos para essa cota.

## 2. Remoção EXATA de um primo com dois triplos

Escolha um primo l e dois triplos admissíveis T_-<l<T_+ na mesma janela. Suponha W(T_±)>=W(l)/2 e, para cada p dos dois triplos, V_p>=W(l)/2. Cada um dos dois modelos extremos retira toda a massa W(l), reduz a massa de um triplo por W(l)/2 e acrescenta W(l)/2 aos semiprimos associados a cada um dos seus três fatores, respeitando capacidades. Os dois preservam massa, A0 e todas as incidências. O primeiro tem Delta A=W(l) log(T_-/l)<0 e o segundo tem Delta A=W(l) log(T_+/l)>0.

A combinação convexa com peso

    theta=log(T_+/l)/log(T_+/T_-)

no primeiro modelo e 1-theta no segundo está em [0,2], elimina completamente o primo l, preserva todas as incidências, A0 e A EXATAMENTE. Se algum semiprimo for compartilhado entre modelos, a convexidade das capacidades continua suficiente. Não se exige igualdade de produtos de primos distintos; os coeficientes são reais, não necessariamente racionais. A prova da igualdade logarítmica usa a fórmula simbólica de theta, não uma aproximação de ponto flutuante. A parcela par E^sf aumenta exatamente W(l)log l; a parcela ímpar dos primos diminui a mesma massa. Os quadrados próprios e qualquer contribuição apoiada em não livres de quadrados permanecem intocados.

Como todas as mudanças têm fatores >z, qualquer filtro de coprimalidade Q com fatores <=z é constante no suporte; portanto a preservação de A, A0 e das incidências é simultânea para todos esses Q. Em particular, para z=n^(1/20), os Q<=n^(1/100000) das etapas 65–66. Toda marginal conjunta da etapa 66 é combinação linear das incidências d<=n e, portanto, preservada. Isso inclui pesos separáveis ou não. Não se preservam automaticamente incidências de divisores >D, classes de resíduos, A0 condicionado a um primo grande, a marginal longa de contagem, ou a multiplicatividade. De fato a alteração de L=1_{P+(t)>sqrt(t)} é C'/2, pelo mesmo balanço (primos e semiprimos têm L=1, triplos têm L=0). Este dado distingue a classe mas contém os primos e exige uma estimativa não circular.

## 3. Limite geométrico da obstrução e decisão

Se todos os pares de um triplo excedem D, então T²=(pq)(pr)(qr)>D³, donde D<T^(2/3)<B^(2/3)=(n+1)^(4/3). Assim, no nível D>=B^(2/3), esta classe específica de triplos invisíveis deixa de existir. Não é uma prova de que toda obstrução de paridade desaparece nesse nível. A etapa 66 não alcança esse nível; não se afirma a distribuição de incidências até D>n. O exemplo finito mostra que apenas estender a precisão de marginais até n, ou moderadamente acima de n, não garante identificação de cada primo. Ele não demonstra a existência assintótica de tais configurações, nem elimina todos os primos de uma janela nos testes abaixo.

A próxima direção fundamentada é estudar a capacidade do hipergrafo, ou a incidência de pares acima de n em escalas que consigam distinguir triplos equilibrados; evitar outra otimização da precisão de dados já preservados. A cota pontual real E^sf_Q/H<2 com margem fixa segue em aberto.

Referência primária contextual: A. Granville, Sieving intervals and Siegel zeros, DOI 10.4064/aa201002-25-6, https://dms.umontreal.ca/~andrew/PDF/SievingSiegel.pdf , p.2, conferida visualmente nesta rodada (exemplos de Iwaniec e Selberg sobre a barreira de paridade). Os critérios de hipergrafo e a interpolação logarítmica são deduzidos aqui, não atribuídos ao artigo. Não se reivindica originalidade científica.

## 4. Testes executados

O corpo da função run em incidence_hypergraph_obstruction_test.js foi realmente executado em V8; publicamos sua representação textual. Crivo SPF até 2049²-1. Bases 128,136,...,2048; níveis D=floor(n^(1+s)), s=0,0.05,0.15, e corte z=n^0.05. Os pesos têm numeradores BigInt 30(t-X)^2(B-t)^2 e denominador H^4. O algoritmo guloso calcula minorante de capacidade de remoção SEM a igualdade de log; a majorante não é o ótimo. Para os certificados de um primo, escolhe um único semiprimo com maior massa em cada vértice (condição suficiente, não necessária). As duas perturbações extremas são verificadas exatamente para TODOS os divisores observados, A0, limites de pesos e coeficientes simbólicos de log; a interpolação exata é provada na seção 2. Theta impresso em ponto flutuante é apenas ilustrativo. As razões agregadas são diagnósticas de ponto flutuante, não limites assintóticos.

Relatório:
```json
{
  "checks": 1271773,
  "stats": {
    "0": {
      "windows": 241,
      "eligibleTriples": 3821,
      "greedyPositive": 238,
      "upperAllowsAll": 0,
      "greedyAllowsAll": 0,
      "exactSingleWindows": 223,
      "exactSinglePrimes": 18481,
      "totalC": 36775.33687345603,
      "totalGreedy": 2817.331656815257,
      "totalUpper": 6831.188308798283,
      "maxGreedyRatio": 0.16010624836446563
    },
    "0.05": {
      "windows": 241,
      "eligibleTriples": 3436,
      "greedyPositive": 238,
      "upperAllowsAll": 0,
      "greedyAllowsAll": 0,
      "exactSingleWindows": 220,
      "exactSinglePrimes": 17938,
      "totalC": 36775.33687345603,
      "totalGreedy": 2710.5449696773744,
      "totalUpper": 6382.648770192699,
      "maxGreedyRatio": 0.16010624836446563
    },
    "0.15": {
      "windows": 241,
      "eligibleTriples": 2300,
      "greedyPositive": 234,
      "upperAllowsAll": 0,
      "greedyAllowsAll": 0,
      "exactSingleWindows": 207,
      "exactSinglePrimes": 14423,
      "totalC": 36775.33687345603,
      "totalGreedy": 2056.930879467352,
      "totalUpper": 4455.927221670787,
      "maxGreedyRatio": 0.15704693137496464
    }
  },
  "examples": [
    {
      "s": 0,
      "n": 160,
      "D": 160,
      "prime": 25889,
      "weight": "2565765120",
      "lo": {
        "t": 25647,
        "f": [
          3,
          83,
          103
        ],
        "semis": [
          25743,
          25813,
          25853
        ]
      },
      "hi": {
        "t": 25897,
        "f": [
          19,
          29,
          47
        ],
        "semis": [
          25859,
          25723,
          25709
        ]
      },
      "theta": 0.03185021200916408
    },
    {
      "s": 0,
      "n": 168,
      "D": 168,
      "prime": 28537,
      "weight": "1692904320",
      "lo": {
        "t": 28379,
        "f": [
          13,
          37,
          59
        ],
        "semis": [
          28327,
          28453,
          28261
        ]
      },
      "hi": {
        "t": 28543,
        "f": [
          17,
          23,
          73
        ],
        "semis": [
          28373,
          28451,
          28397
        ]
      },
      "theta": 0.036483995103524125
    },
    {
      "s": 0.05,
      "n": 160,
      "D": 206,
      "prime": 25889,
      "weight": "2565765120",
      "lo": {
        "t": 25647,
        "f": [
          3,
          83,
          103
        ],
        "semis": [
          25743,
          25813,
          25853
        ]
      },
      "hi": {
        "t": 25897,
        "f": [
          19,
          29,
          47
        ],
        "semis": [
          25859,
          25723,
          25709
        ]
      },
      "theta": 0.03185021200916408
    },
    {
      "s": 0.05,
      "n": 168,
      "D": 217,
      "prime": 28537,
      "weight": "1692904320",
      "lo": {
        "t": 28379,
        "f": [
          13,
          37,
          59
        ],
        "semis": [
          28327,
          28453,
          28261
        ]
      },
      "hi": {
        "t": 28543,
        "f": [
          17,
          23,
          73
        ],
        "semis": [
          28373,
          28451,
          28397
        ]
      },
      "theta": 0.036483995103524125
    },
    {
      "s": 0.15,
      "n": 168,
      "D": 362,
      "prime": 28537,
      "weight": "1692904320",
      "lo": {
        "t": 28379,
        "f": [
          13,
          37,
          59
        ],
        "semis": [
          28327,
          28453,
          28261
        ]
      },
      "hi": {
        "t": 28543,
        "f": [
          17,
          23,
          73
        ],
        "semis": [
          28373,
          28451,
          28397
        ]
      },
      "theta": 0.036483995103524125
    },
    {
      "s": 0.15,
      "n": 168,
      "D": 362,
      "prime": 28541,
      "weight": "1205868000",
      "lo": {
        "t": 28379,
        "f": [
          13,
          37,
          59
        ],
        "semis": [
          28327,
          28453,
          28261
        ]
      },
      "hi": {
        "t": 28543,
        "f": [
          17,
          23,
          73
        ],
        "semis": [
          28373,
          28451,
          28397
        ]
      },
      "theta": 0.012160479490399488
    }
  ]
}
```

Não há revisão independente, formalização Lean, limiar efetivo ou verificação de originalidade. A conclusão negativa é sobre uma classe definida de dados e pesos, não sobre a realidade aritmética dos primos. Legendre e RH em aberto. Sem merge, force, PR, build remoto solicitado ou despesa externa.
