# Etapa 104 — Kernel completo uniforme em blocos subpolinomiais por separação de Mellin

13/12/2026. HEAD inicial 627f2ede60fb6dc72f5a4b06a1e527d94f41cab5 (103), main inicial 0799eb736d828bc0009fa33d0c82c3e8db1fd56b. Relidas 35, 97, 99, 102 e 103. A obstrução da 103 era a translação direta da fase de raiz. Em vez de uniformidade aditiva local, usamos uma torção multiplicativa comum aos dois blocos e uma soma parcial no produto. Dedução incondicional quanto a RH; usa o orçamento de defeitos quadráticos e a contagem positiva de 97, não reprovados de forma independente nesta rodada.

## 1. Enunciado e alcance

Fixe 0<a<c<min(b,1/100), b<1, P0=log²(2N), Z_a=exp((log N)^a). Para primos P0<p<q<=Z_a, d=pq, testemunhas ordenadas U,V com P^-(UV)>q, t=dUV livre de quadrados e tau(x)=max(0,min(2log p,log d-|x|)), sejam C_w,S_w os contrastes de 99, restritos a esse corte, com multiplicadores lambda(U)lambda(V) e lambda(V), respectivamente. O kernel original é W_n(t)=30 v²(1-v)², v=(t-n²)/(2n+1), na janela aberta.

Para TODO bloco I=[j,j+M) de bases consecutivas em [N,2N), exp((log N)^b)<=M<=sqrt N, H_I=(j+M)²-j², obtemos

    sup_I |sum_{n in I} F(n;N)|/H_I = o(1), F=C_w ou S_w.      (1)

Na versão relaxada sem liberdade de quadrados, a cota é O((log N)^(a-c)). Exemplo a=1/200, c=3/400, b=1/100: O(log^(-1/400) N). A etapa 103 obtinha esse resultado apenas para peso 1. A faixa de âncoras desta etapa ainda tem massa triangular divergente segundo 97/102; não cobre todas as âncoras de 99. Não é controle de cada janela.

## 2. Separação exata da fase e variação do resto

Escreva e(x)=exp(2 pi i x), A=j², B=(j+M)². Para A<=t<=B,

    sqrt(t) = j + (j/2) log(t/j²) + R_j(t),
    R_j(t)=sqrt(t)-j-j log(sqrt(t)/j).

Com x=sqrt(t)-j, 0<=x<=M, temos R_j=x-j log(1+x/j), derivada em x igual a x/(j+x)>=0. Logo 0<=R_j<=M²/(2j). Para k inteiro e t=dUV,

    e(k sqrt(t)) = (d/j²)^(i pi k j) U^(i pi k j) V^(i pi k j) e(k R_j(t)). (2)

O fator e(kj) é 1. O resto tem variação total <= pi |k| M²/j. Não se descarta o resto nem se exige que t seja próximo de um inteiro no índice de V. A frequência multiplicativa pi k j depende do início do bloco, mas é a MESMA para todos os U e V. Para M<=sqrt N a variação é O(|k|). Se todo prefixo A<t<=T da casca satisfaz uma cota D para a soma com a fase multiplicativa, a soma parcial de Abel fornece cota (1+pi |k| M²/j)D para a fase de raiz. O prefixo pode ser arbitrariamente curto; D será normalizado pelo H_I original, não pelo seu próprio comprimento.

## 3. Entrada analítica complexa e uniformidade na torção

Fonte primária: Matomäki, Radziwiłł e Tao, An averaged form of Chowla's conjecture, Algebra & Number Theory 9 (2015), 2167–2196, DOI 10.2140/ant.2015.9.2167, https://msp.org/ant/2015/9-9/ant-v9-n9-p04-p.pdf . Conferidos visualmente (1-6) p.2171, (1-12) p.2173, Teorema A.1 p.2189. Usamos A.1 (funções multiplicativas complexas), não a versão real de 103, nem uma troca ilegítima de supremo com integral de 1.7.

Fixe |k|<=log N, g(v)=lambda(v)1_{P^-(v)>q} v^(i pi k j), função completamente multiplicativa e de módulo <=1. Para escalas X comparáveis à faixa [N/(2d),4N], X=N^(1-o(1)), o parâmetro M(g;X) de (1-6) é

    inf_{|s|<=X} sum_{r<=X, r primo} (1-Re(g(r)r^(-is)))/r.

Todos os termos são não negativos. Ponha Y=N², eps=1/12. Na faixa exp((log Y)^(2/3+eps))<=r<=X, temos r>q. O integrando é (1+Re r^(i(pi k j-s)))/r. A altura |pi k j-s|<=Y para N grande. Use a cota inferior da soma restrita em (1-12), com o caráter trivial e parâmetro Y; retire os primos X<r<=Y a custo <=2 sum 1/r=O(1) por Mertens, já que log X~log N. Resulta uniformemente

    M(g;X)>=(1/4) log log N-O(1), M(g;X)<=2 log log X+O(1).

Não se exige não-anulação relativa do crivo, nem se usa apenas a não pretensiosidade qualitativa. O fato de k e j variarem não altera esta cota; aplicar a estimativa apenas até altura X sem o alargamento a Y seria insuficiente.

Com K=ceil(log^c N), h=floor(M/(dK)), temos h>=10, h<=X e log h>=(log N)^b/2 para N grande (b>a). O teorema A.1 fornece

    (1/X) integral_X^{2X} |(1/h) sum_{x<=v<=x+h} g(v)|² dx
      << exp(-M(g;X)) M(g;X) + (log log h/log h)² + log^(-1/50) X.

Para h inteiro, quase todo x em (m,m+1) dá exatamente m<v<=m+h; extremos inteiros têm medida zero. Usando intervalos diádicos com extremos inteiros (ou diferença de O(1) inícios por arredondamento), Cauchy-Schwarz dá para G_h(v)=h^-1 sum_{l=1}^h g(v+l)

    (1/X) sum_{X<=v<2X} |G_h(v)| << log^(-c) N.             (3)

O primeiro termo após raiz é O(log^(-1/8) N sqrt(log log N)), o segundo O(log log N/log^b N), o terceiro O(log^(-1/100) N). Os três são O(log^(-c) N). Não há exceção em j nem em k dentro do corte.

## 4. Smoothing transposto para cada prefixo e camada

Retire temporariamente liberdade de quadrados. Fixe p,q, camada 0<=s<2log p e A<=T<=B. Em A<dUV<=T, exp(s)/d<U/V<d exp(-s), cada banda J(U) de V é um intervalo inteiro (inclusive vazio) e U,V em [N/d,2N], com ajustes inofensivos de extremos. O coeficiente exterior alpha(U) é U^(i pi k j)1_{P^-(U)>q}, opcionalmente vezes lambda(U); módulo <=1. O fator constante de (2) pode ser omitido. Quadrados internos são impossíveis pois p,q ocorrem uma única vez.

A mesma desigualdade de bordas da etapa 103 vale para g COMPLEXA:

    |sum_{v in J} (g(v)-G_h(v))| <= h+1.

O erro ao somar U é O(Nh)=O(H_I/(dK)), independentemente de T. Transponha a soma suavizada, tire o módulo do coeficiente exterior e retire a condição de razão apenas no majorante positivo. Para cada v conte U rugoso na banda MAIS LARGA A<dUv<=B, de comprimento Y_v=H_I/(dv)>=M/d (pois v<=2N). A cota de Bonferroni da seção 3 de 103 vale uniformemente, O(Y_v/log q): o corte par k_B=2ceil(50 log log N) produz erro de pisos O(q^k_B) absorvido por Y_v/log q, e a cauda de densidades é O(log^(-100) N). Isso evita exigir que os prefixos arbitrariamente pequenos tenham comprimento suficiente para o crivo.

A soma transposta é assim

    << H_I/(d log q) sum_{N/d<=v<=2N} |G_h(v)|/v
    << H_I/(d log q) (1+log d) log^(-c) N
    << H_I/d log^(-c) N,

por (3) em O(1+log d) faixas diádicas. Integre as camadas, some p,q, use sum_{p<q<=Z_a} log p/(pq)<<log Z_a por TNP/soma parcial. A cota de todos os prefixos da fase multiplicativa é O(H_I log^(a-c) N), uniforme em j,T,k. Abel em (2) dá para cada modo

    |T_k| << (1+|k|) H_I log^(a-c) N.                       (4)

O modo zero é incluído, mas não constitui a novidade. A modulação multiplicativa torna a suavização legítima também para os modos não nulos. Não se somam conjuntos excepcionais.

## 5. Reconstrução do kernel físico

Para t na janela de n, y=sqrt(t)-n, v=(t-n²)/(2n+1), vale v-y=(y²-y)/(2n+1); com |w'|<=15, |w(v)-w(y)|<=15/(4H_n). A série complexa de 99, conferida pelo sinal de w'''(1)-w'''(0)=720, é

    w(y)=1+sum_{k!=0} c_k e(ky), c_k=-720/(2 pi k)^4.

Equivalentemente a série de cossenos tem coeficiente -90/pi^4, não -45/pi^4 (este último é o coeficiente COMPLEXO). A fórmula em 99 no repositório está correta; a síntese em cossenos daquela rodada tinha fator 2 omitido.

Para majorar a massa positiva relaxada sem depender de uma assíntota, mesmo sem crivo, fixe U em [N/d,2N]. A contagem de V na casca é <=H_I/(dU)+1. Some U, integre camadas: O(H_I log p (1+log d)/d + N log p). Como M>>d uniformemente, o segundo termo é absorvido. Some p,q pelo TNP/soma parcial: B_0/H_I<< (log Z_a)^2. Logo o erro de substituir o kernel é O(H_I log^(2a) N/N), desprezível. Os modos |k|>floor(log N) custam O(H_I log^(2a-3) N). Nos restantes aplique (4) e sum |c_k|(1+|k|)<infinito, obtendo O(H_I log^(a-c) N) no modelo relaxado.

Restaure mu²(t)=1 usando 97 seção 4, por janela, com peso 1: para primos repetidos r<=n^(1/100) a massa principal é <<H_n sum_{q>P0} log² q/q² = O(H_n log² P0/P0), mais n^(3/4+1/100+o(1)). Para r maior, a cota de divisores e a contagem de quadrados de 97 dão o(H_n). O corte Z_a é menor que o Z de 97; vale uniformemente para N<=n<2N. A restauração custa o(H_I), pois o kernel é limitado. Isso prova (1), reutilizando explicitamente 97. Pelo projetor e simetria de 99, S_w é a contribuição assinada real da paridade par nessa subfamília. Para a massa triangular positiva, a assíntota de 97/102 é B_0/H~2 exp(-2gamma) a log log N; não é uma cota inferior de S_w. O filtro primorial de 82/83 não afeta essas âncoras quando N grande, como em 99.

## 6. Testes executados e limites

Executado o corpo run de mellin_kernel_smoothing_test.js em V8 duas vezes antes da criação da árvore. Resultado desta execução:
{
  "rows": 3600,
  "bands": 958700,
  "phaseChecks": 274640,
  "smoothingChecks": 402320,
  "transposeChecks": 3600,
  "abelChecks": 3600,
  "kernelChecks": 274640,
  "maxPhaseError": 4.281915298069673e-11,
  "maxAbelError": 6.514591117476099e-10
}

Os testes usam fatores pequenos, Liouville por fatoração, camadas s=log(ell) e desigualdades de produtos em inteiros exatos abaixo de 2^53. Fases complexas, Abel e suavização em ponto flutuante com tolerâncias explícitas; não certificam as estimativas analíticas, o regime assintótico ou Lean. Não há execução separada em Node.

Decisão: substituir a aproximação aditiva variável por Mellin + Abel com frequência comum. O kernel completo passa de escala polinomial em média (101) a subpolinomial uniforme para uma subfamília, sem afirmar extensão a toda a faixa de 101. A escala mínima M ainda cresce, o orçamento de âncoras exige a<c e h=floor(M/(dK))>=10; em M=1 a construção falha. Não melhora R_Q de quadrados próprios, semiprimos, fatores repetidos, controle global E_Q/H<2, nem prova Legendre ou RH. Sem revisão independente, originalidade estabelecida ou certificação Lean. Não se solicitou merge, force, PR upstream, build remoto oneroso ou despesa externa.
