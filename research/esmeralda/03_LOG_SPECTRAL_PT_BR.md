# Etapa 03 — Kernel logarítmico e interferência espectral

09/12/2026. Pesquisa independente. A identidade da Etapa 01 e o contramodelo da Etapa 02 motivam a mudança de foco para as fases dos zeros. Usamos RH explicitamente como hipótese, sem nova certificação da demonstração de Alpöge. As fórmulas de Mellin e os lemas abaixo são derivações em texto; não estão formalizados em Lean e não constituem prova de Legendre.

## 1. Escolha e transformada do kernel

Para n>=2, sejam a=n², b=(n+1)², c=n(n+1)=sqrt(ab), L=log(1+1/n). Assim a=c exp(-L), b=c exp(L). Defina w(v)=max(0,1-|v|) e

    K_n(t) = sqrt(a/t) w(log(t/c)/L).

Em t>0, temos 0<=K_n<=1; o kernel é positivo exatamente em (a,b). É contínuo e suave por partes, não C-infinito. Esta variante de trabalho não é alegada como um kernel novo na literatura.

Sua transformada de Mellin F_n(s)=integral K_n(t)t^(s-1) dt resulta, pela mudança de variável t=c exp(Lv), em

    F_n(s) = n c^(s-1/2) L H((s-1/2)L),
    H(z) = integral_{-1}^1 (1-|v|) exp(zv) dv
         = 2(cosh z-1)/z² = [sinh(z/2)/(z/2)]²,
    H(0)=1.

A fórmula segue pela integração em [-1,0] e [0,1]. No ponto s=1/2+i gamma, H(i gamma L)=sinc²(gamma L/2) é real e não negativa.

## 2. Identidade espectral exata sob RH

A fórmula explícita de Riemann para um peso de suporte compacto longe de 1 e contínuo, suave por partes como K_n, fornece

    S_n = sum_k Lambda(k) K_n(k)
        = F_n(1) - sum_rho F_n(rho) - sum_{j>=1} F_n(-2j).

A identidade também pode ser obtida da fórmula para psi pela integração por partes, ou por aproximação suave da tenda. Para n fixo, a transformada tem decaimento quadrático na direção vertical, uniformemente no strip crítico; a contagem N(T)=O(T log(T+2)) garante convergência absoluta da soma de zeros. Na passagem por aproximação suave em coordenada log, um molificador simétrico compacto de integral 1 fornece fator transformado uniformemente limitado no strip, permitindo convergência dominada. O suporte permanece distante de 1.

Sob RH, e contando multiplicidades, o pareamento dos zeros conjugados dá

    S_n = M_n - 2 n L C(n) - V_n,
    C(n) = sum_{gamma>0} sinc²(gamma L/2) cos(gamma log c),
    M_n = n sqrt(c) L [sinh(L/4)/(L/4)]² ~ n,
    V_n = sum_{j>=1} F_n(-2j)
        = integral_a^b K_n(t)/(t(t²-1)) dt,
    0 <= V_n <= (b-a)/(a(a²-1)) = O(n^-5).

A soma C(n) não é um somatório sobre zeros apenas até uma altura fixa. A derivação usa TODOS os zeros não triviais na linha crítica.

## 3. Critério suficiente para Legendre

Conforme a Etapa 01, potências próprias de primos contribuem no máximo

    B_n = log b sum_{3<=k<=floor(log_2(b-1))} 1/k
        = O(log n log log n).

O expoente 2 não contribui porque os extremos são quadrados consecutivos. Para k>=3, a concavidade de t^(2/k) limita a no máximo um inteiro possível para a base de cada potência.

Portanto, se

    C(n) < (M_n - V_n - B_n)/(2 n L),

existe um primo no intervalo aberto. O lado direito é assintoticamente n/2, pois nL tende a 1. Uma cota uniforme C(n) <= (1/2-epsilon)n para algum epsilon>0 e n suficientemente grande bastaria. C(n)=o(n) seria mais forte que o necessário.

A não negatividade de S_n já fornece C(n)<=(M_n-V_n)/(2nL). O problema não consiste em recuperar essa desigualdade tautológica, mas em estabelecer uma margem positiva suficiente para excluir que toda a massa aritmética seja de potências próprias. Não foi demonstrada tal margem uniforme. A conclusão para todos os n exigiria também fechar a faixa finita.

## 4. Redução rigorosa da região de alturas

Para n suficientemente grande, coloque T_- = n/(log n)^2 e T_+ = n(log n)^2. Usando |cos|<=1, sinc²(z)<=min(1,1/z²) e L~1/n:

- Baixas alturas: a contribuição absoluta de 0<gamma<T_- é <= N(T_-)=O(n/log n).
- Altas alturas: a contribuição absoluta de gamma>T_+ é O(n² sum_{gamma>T_+} gamma^-2). Por soma diádica e N(T)=O(T log(T+2)), a última soma é O(log(T_++2)/T_+). Logo a contribuição é O(n/log n).

Assim C(n) = C_mid(n) + O(n/log n), com C_mid restrito ao intervalo [T_-,T_+]. A redução usa constantes assintóticas não explicitadas; não é um certificado de cauda para a simulação com 80 zeros.

A estimativa absoluta da soma completa é apenas O(n log n): aplique N(n)=O(n log n) abaixo de n e a estimativa de cauda acima de n. É preciso explorar os sinais das fases, não apenas a intensidade do decaimento.

### Relação com correlação de pares

Expandir o módulo quadrado da soma exponencial ponderada introduz diferenças gamma-gamma'. Isso aponta naturalmente para Montgomery e Goldston–Montgomery. Entretanto, o controle médio quadrático em intervalos, mesmo muito bom, não exclui pontos excepcionais na sequência discreta c=n(n+1). Não podemos transformar uma estimativa em média em uma afirmação para todos os n.

## 5. Experimento reproduzido

Com Python e mpmath 1.3.0, no ambiente local:
 
    python log_spectral_test.py --test
    python log_spectral_test.py --zeros 80 --max-n 30

4/4 testes aprovados (0.203 s). Verificações de suporte, Mellin por quadratura, fase, limite de potências e zeros triviais. A altura do último dos 80 zeros é aproximadamente 201.264752. Comparação em 29 janelas consecutivas, n=2..30:

| n | M_n | S_n aritmético | C truncada | C total inferida | Limiar suficiente | Resíduo absoluto |
|---:|---:|---:|---:|---:|---:|---:|
|2|1.993178|1.846338|0.080983|0.084151|0.770973|0.003169|
|5|4.996540|5.916338|-0.516823|-0.504595|1.200770|0.012227|
|10|9.998108|12.357112|-1.249764|-1.237544|2.854941|0.012220|
|20|19.999008|19.710335|0.322378|0.147915|6.447724|0.174463|
|30|29.999328|29.077415|0.641855|0.468597|10.608987|0.173258|

Resíduo absoluto máximo nas 29 janelas: 0.546345, em unidades da soma C. Peso de primos genuínos positivo: 29/29. O C total é inferido de M_n-V_n-S_n, sob RH, e não obtido por uma computação independente de todos os zeros. A aritmética flutuante e a cauda não estão certificadas; nem a observação do resíduo nem os testes verificam uma desigualdade assintótica. O cálculo foi escolhido para auditar a identidade, não para competir com verificações massivas já existentes.

## 6. Literatura e uma referência particularmente relevante de novembro de 2026

- Fórmula de Riemann–von Mangoldt: https://mathworld.wolfram.com/Riemann-vonMangoldtFormula.html
- Languasco, Perelli e Zaccagnini (2012), relações entre correlação de pares e variância de primos em intervalos curtos: https://doi.org/10.1016/j.jmaa.2012.04.058
- Sorenson e Webster (2025), verificação de Legendre/Oppermann até 7.05e13: https://doi.org/10.1007/s40993-024-00589-4
- O'Neill, Kirkby, Astra e Fable, preprint de 24/11/2026: https://charlesponeill.com/maths-releases/legendre/ . Texto: https://charlesponeill.com/maths-releases/legendre/legendre.pdf . Código: https://github.com/charlieoneill11/maths-releases/tree/main/legendre .

Esse preprint reivindica primos entre potências consecutivas de expoente 11/5, e extensão da verificação computacional de Legendre até 10^14. Segundo o próprio texto, parte do arquivo de certificados é privada e a verificação independente não é integral. A parte analítica usa RH, uma função teste de doze modos de cosseno, estimativas de Brun–Titchmarsh e outros resultados publicados; a formalização Lean indicada depende de RH e de cinco resultados tomados como hipóteses. O apêndice usa também a contribuição com sinal de zeros conhecidos num regime finito. O expoente 11/5 não equivale a 2.

O diagnóstico de pesquisa deve portanto comparar nosso kernel com a função teste e o orçamento espectral da seção 4 desse preprint. Não há evidência de que nossa formulação anteceda ou tenha influenciado essa publicação. A condição de fase proposta aqui não é alegada como original antes da revisão de literatura.

## 7. Próxima etapa

Derivar e comparar o funcional de custo espectral do preprint 11/5 com o do kernel triangular; examinar se funções teste otimizadas e cotas sobre fases preservam uma margem na escala sqrt(x). Isolar o termo logarítmico que impede alcançar o expoente 2, sem confundir melhora de constante com eliminação assintótica do log. Qualquer tentativa via correlação de pares precisa justificar a uniformidade nos pontos log(n(n+1)).

Preservada a main. Sem PR upstream ou alteração nos arquivos da demonstração. Sem gastos. Lean/Lake ausentes localmente, formalização pendente.
